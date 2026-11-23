# Protocol: the eleven negative controls through the command line (pre-data)

**Date written:** 2026-11-11. **Status:** revised 2026-11-11 before any command-line run; the owner delegated its approval to the orchestrating session ("do 1 and 2 you, or call opus"). Nothing in this study has been run through the command line. Once approved, this file and the driver are committed and pushed before the first run, and the commit hashes are recorded in the evidence entry.
**Origin:** Call B (Opus 5.5, 2026-11-11), item iii3 / register entry C11: the eleven registered negative controls (`validation/negative/`) call internal functions, and for most of them any exception counts as a refusal, so they do not show that a user running the shipped command gets a typed refusal instead of a crash or a silent success.

## Question
For each registered case (NEG-001 to NEG-011), does the **shipped command line**, given the same malformed input, (a) refuse with a typed error, (b) crash with an unexpected error, (c) exit 0, or (d) have no command-line route to that input?

## What is held fixed
- **Inputs:** the files written by the existing writers in `validation/negative/cases.py` (`write_truncated_pose`, `write_zero_pose`, `write_two_ligand_complex`, `write_bond_order_cases`, `write_covalent_cases`, `write_full_selenomethionine_complexes`, `write_unparameterized_metal_complex`, `write_gapped_receptor`, `write_nucleic_acid_complex`, and the chain-ID and coordinate-width cases). No new malformed inputs are invented; the existing ones are reused unchanged.
- **Tree and environment:** the `src/` of Dock2MD `main` at the commit recorded by the driver, workstation environment `dock2md` (RDKit 2026.03.6) with `PYTHONPATH=<tree>/src` and `PYTHONNOUSERSITE=1`; the dispatch uses `dock2md ...` or `python -m dock2md ...`, never `python -c` (repository rule 0.6). GROMACS on `PATH` (NEG-005, NEG-011 need it). One process at a time.
- **Package code is not changed by this study.**

## Classification (fixed before the run)
Read from the process, not from the exit code alone (L43: refusals and crashes both exit 1). The inputs are small synthetic fragments, so a command can refuse them for an incidental reason (a protein too small, a missing atom) before the intended check runs; a typed refusal alone therefore does not count as the control working.
- **refused-intended:** exit code non-zero, a stderr line `DOCK2MD_OUTCOME: typed_error <Class>`, **and** `<Class>` equals the exception class the existing probe observed for that case (table below) **and**, where the table gives one, the message contains the listed phrase.
- **refused-other:** non-zero exit with a typed marker, but a different class or without the phrase. Reported with its message; **not** counted as the control working.
- **crashed:** non-zero exit with `DOCK2MD_OUTCOME: unexpected_error <Class>`, or a Python traceback, or no outcome line.
- **succeeded:** exit code 0. For the controls this is a **failure of the control** (the input should be refused).
- **no CLI route:** no command in `dock2md --help` accepts that input in the way the probe feeds it; the driver records the reason. This is **not** counted as a pass or a fail.
A case with several sub-runs (below) takes its **worst** sub-run (order: succeeded, crashed, refused-other, refused-intended); every sub-run is listed.

Intended refusal, from the existing probes' observed results (`postfix_rerun_2026-11-11/t1/NEG-*.json`, read before any CLI run):
| Case | Class the probe observed | Phrase the message must contain |
|---|---|---|
| NEG-001 | `LigandDetectionError` | (class only) |
| NEG-002 | `LigandDetectionError` | `--ligand-resname` |
| NEG-003 | `PreparationError` | `gap` |
| NEG-004 | `LigandAdmissibilityError` | `covalently` |
| NEG-005 | `PreparationError` or `UnsupportedResidueError` (amended, see below) | `MSE` |
| NEG-006 | `UnsupportedMetalError` or `UnsupportedResidueError` (amended, see below) | `MO (no entry` |
| NEG-007 | `PDBQTParseError` | `truncated` |
| NEG-008 | `FileParsingError` | `Pose 1 not found` |
| NEG-009 | `ChainIDExhaustionError` | `chain ID` |
| NEG-010 | `CoordinateFieldOverflowError` | `coordinate` |
| NEG-011 | `UnsupportedResidueError` | `DT` |

**Amendment 2026-11-11, after route-finding trial runs 1 and 2 and before the official run.** The trials showed that `md prepare` refuses the NEG-005 (selenomethionine) and NEG-006 (molybdenum ion) inputs earlier than the original probes do: DD-471's name-based residue check raises `UnsupportedResidueError` naming the residue (`MSE`, `MO`), before `pdb2gmx` (NEG-005's probe observed `PreparationError`) and before the DD-456 metal gate (NEG-006's probe observed `UnsupportedMetalError`). The purpose of both controls is that the unparameterisable residue or ion is refused and named, not silently substituted or dropped, so the accepted class for these two cases is widened to either class, with the message required to name the residue. This amendment was made knowing the trial results; both trial outcomes are reported with the official run. A consequence to state in the evidence: through the command line those two inputs never reach the inner checks the original probes exercise.

## Mapping from case to command (to be completed in the driver before the first run)
| Case | Probe calls | Candidate CLI route | Notes |
|---|---|---|---|
| NEG-001 | `restore_ligand_chemistry_from_complex` | `prepare-complex` (or `md prepare --complex`) | |
| NEG-002 | `detect_ligand_residue` | `prepare-complex` without `--ligand-resname`; message must suggest `--ligand-resname` | |
| NEG-003 | `refuse_chain_gaps` | `md prepare` | message must suggest `TER` |
| NEG-004 | covalent admissibility check | `prepare-complex` / `md prepare` | |
| NEG-005 | `md_receptor_extraction` + `pdb2gmx` | `md prepare` | GROMACS needed |
| NEG-006 | `gate_structure` | `md prepare` | |
| NEG-007 | `DockingPoseParser().parse` | `build` or `interactions` with the truncated pose | |
| NEG-008 | `DockingPoseParser().parse` | same, empty result | |
| NEG-009 | `resolve_ligand_chain_id` | `build` with a receptor that uses every chain identifier | may have no route |
| NEG-010 | `PDBFormatter` | `build` with a coordinate beyond the PDB field width | may have no route |
| NEG-011 | nucleic-acid residue scope | `md prepare` with the DNA complex | GROMACS needed; nucleic-acid half only |
Sub-runs (the existing probes take several inputs per case): NEG-001 with the PDB reference and with the SDF reference that has an empty bond block; NEG-004 with the LINK record and ligand named, and without LINK and auto-detected (both must be refused); NEG-005 and NEG-011 with every input the probe feeds. The driver must name the command(s) per case (or "no CLI route", with the reason) and be committed **before** the official run. **Route finding:** exploratory trial runs to find which command accepts an input are allowed, are logged with their outputs in the evidence entry, and a route is searched for at most 30 minutes per case; after that the case is recorded as "no CLI route found". The trial runs are not the result; the one official run of the committed driver is.

## Endpoints and reporting
Counts per class with the denominator 11 (and the number with no route), each case listed with its command line and classified outcome. No rate, no confidence interval and no comparison with the existing result is claimed beyond "the same inputs through the command line give these outcomes". Refusals and crashes are reported separately (repository rule 0.8).

## Deviations
If the driver itself is wrong (a mistyped path, a missing tool), it is fixed and the whole study re-run, with both runs reported; no case is re-run alone. A result is never "corrected" by changing an input after it is seen. A **crashed** or **succeeded** outcome is a package finding and becomes a DD or DN (repository rule 0.1); it is not worked around.

## What this does not show
That every malformed input is refused, anything about inputs other than these eleven, behaviour on another platform or RDKit version, or the membrane half of NEG-011.
