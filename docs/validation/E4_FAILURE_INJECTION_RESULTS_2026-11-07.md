# E4 failure-injection comparison: results, 2026-11-07

Protocol: `E4_FAILURE_INJECTION_PROTOCOL_2026-11-07.md`, committed at `9a0e9c6d` (2026-11-07T20:04:23+06:00), before the first run (CONTROL, 20:06:38+06:00). Fixture builder, baseline script and driver committed at `609904ef` (20:06:09). Baseline repair 1 at `6327defb` (20:07:10): the first CONTROL run of arm B stopped at `editconf` because acpype writes `jz4_NEW.pdb` only for a `.pdb` input; the script now reads `jz4_GMX.gro`. Dock2MD `src/` is identical to `origin/main` `8d9a1b07`. Machine-readable record: `E4_FAILURE_INJECTION_RESULTS_2026-11-07.json`. Raw logs: `/mnt/d/Research_works/Dock2MD/Claude/e4_failure_injection_2026-11-07/runs/`.

| Case | Injected fault | Arm D (Dock2MD CLI) | Arm B (scripted Lemkul tutorial) |
|---|---|---|---|
| CONTROL | none | end point reached (exit 0) | end point reached (exit 0, EM converged in 590 steps) |
| NEG-001 | reference without bond orders | refused, fault not named (`.pdb` is not a supported reference format) | silent success |
| NEG-003 | residues 60 to 62 deleted | refused, fault named (gap THR 59 -> ALA 63) | silent success (`pdb2gmx` printed `Long Bond (938-940 = 0.392569 nm)`, which is not on the key-phrase list) |
| NEG-004 | ligand at 1.82 A from CYS 97 SG, with LINK | refused, fault named (covalently connected, LINK/CONECT) | silent success |
| NEG-005 | MET 106 -> MSE | refused, fault named (`pdb2gmx`: MSE106 of type 'Other') | refused, fault named (same `pdb2gmx` error) |
| NEG-006 | Mo ion 2.4 A from CYS 54 SG | refused, fault named (UnsupportedMetalError, MO A:201) | refused, fault named (`Residue 'MO' not found`) |
| NEG-007 | pose truncated inside an atom record | refused, fault not named (`EOF hit while reading atoms` / `Unable to parse ligand`) | crashed (Open Babel: "Not enough atoms to match atom count (11)", exit 0; acpype traceback, exit 19) |
| NEG-008 | pose with zero atoms | refused, fault named (`Docking pose has no heavy atoms`; the key-phrase match is `0 atoms` on the INFO line before it) | crashed (acpype traceback, exit 19) |

**Silent success** on the 7 comparable cases: arm B 3 of 7 (NEG-001, NEG-003, NEG-004; exact 95% CI 0.10 to 0.82); arm D 0 of 7 (0 to 0.41). These are descriptive figures. Arm D crashed 0 times and arm B 2 times. On NEG-001, arm B's guessed chemistry was correct (Open Babel perceived `CCCc1ccccc1O`, which is 2-propylphenol). NEG-002, 009, 010 and 011 were excluded as non-comparable and not run.

**Key-phrase positive control:** for 6 of the 7 lists, the list matches the message of its own internal probe. The NEG-008 list does not match its probe's message, `Pose 1 not found in ...`; this is reported here and the list was not edited.
