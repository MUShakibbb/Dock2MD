# T8 MD-side scope probe: protocol, 2026-11-08

**Status: pre-specified (Lane 3), draft until committed.** This file and `validation/md_scope_probe/run_t8.py` are committed, and their commit SHA recorded in the results file, before the first run. "Pre-specified", not "pre-registered". Amendment 0 (section 9) records an independent methods review done before any run; amendments are listed in section 9; any analysis added after results exist is labelled post hoc. **Preparation only: no `mdrun`, no minimisation, no production MD of any kind** (owner decision D-01).

## 1. Question

Where does the MD preparation of `dock2md md prepare` stop, and does it stop loudly? For one real PDB entry per scope category, a user supplies the unedited RCSB PDB file (and the CCD ideal SDF of a designated ligand) and runs the shipped template with the files under its default names. The question is which of the outcome classes of section 4 occurs, with the reason in each case. It is a scope table, not a success rate: eleven systems chosen by a rule are not a sample of anything.

The claim being tested is the one the paper makes about MD scope: unsupported inputs are refused or recorded, not silently altered. The case that would contradict it is `ran after silent alteration` (section 4).

## 2. Systems (fixed before any run)

Selection, stated as it was done: **four entries came from a search rule and seven were named.** For the search classes (apo protein, selenomethionine, glycoprotein, iron-sulfur cluster) the rule is: take the first 40 RCSB full-text hits, sorted by release date ascending, for the query string in `validation/md_scope_probe/candidate_search.py` (`lysozyme`; `selenomethionine SeMet`; `glycoprotein N-glycosylation N-acetylglucosamine`; `iron-sulfur cluster ferredoxin 4Fe-4S`), restricted to X-ray entries at 2.5 A or better released before 2020-01-01, and keep the first whose mmCIF passes the class test in that file (apo: no non-water heteroatom; selenomethionine: at least 2 MSE; glycoprotein: NAG present and at least 3 distinct sugar residue names among NAG, BMA, MAN, FUC, GAL; iron-sulfur: SF4 or FES present). The other seven entries are named, well-known entries, checked in the mmCIF for the feature the class needs. Entries checked and dropped before this file was written: 1CXA (the first covalent-inhibitor search hit; its link is a heme thioether, so the test was too loose and the class uses a named entry), 3KS3 (carbonic anhydrase with no inhibitor), 1AKI and 2FDN (named alternatives not used), 1CIL (already in the corpus). The search output of the first run was not saved; `candidate_search.py` is re-run before the first study run and its output saved (section 8), and a different outcome from the first run would be an amendment before any study run.

| # | Class | Entry | How chosen | Verified in the mmCIF | Template | Designated ligand |
|---|---|---|---|---|---|---|
| 1 | apo protein | 1LYZ | rule (first search hit with no non-water heteroatom, 2.0 A) | no HETATM besides water | `apo` | none |
| 2 | heme enzyme | 1A6M | named (sperm-whale myoglobin) | HEM, OXY, 2 SO4; 1 polymer chain; 1.0 A | `standard` | HEM |
| 3 | two ligands, NADP cofactor | 1RX2 | named (E. coli DHFR) | FOL, NAP, MN, BME (BME bonded to a cysteine SG); 1 polymer chain; 1.8 A | `standard` | FOL (NAP is the second ligand) |
| 4 | phosphorylated residue | 1ATP | named (PKA) | SEP, TPO, ATP, 2 MN; 2 polymer chains (PKA and the 20-residue inhibitor peptide); 2.2 A | `standard` | ATP |
| 5 | selenomethionine | 1MWR | rule (`MSE` >= 2, 2.45 A) | 30 MSE, 2 polymer chains, 4 CD, 4 CL; 2.45 A | `apo` | none |
| 6 | glycoprotein | 2BAT | rule (NAG >= 1 and >= 3 sugar residues, 2.0 A) | NAG x7, BMA, MAN, NGK, FUL, SIA (free, no covalent link), CA; 1 polymer chain; 2.0 A | `standard` | SIA |
| 7 | nucleic-acid complex | 1TUP | named (p53 core domain with DNA) | 5 polymer chains (3 protein, 2 DNA), 42 nucleotides, 3 ZN; 2.2 A | `apo` | none |
| 8 | membrane protein | 2RH1 | named (beta2-adrenergic receptor) | CAU, CLR x3, PLM (bonded to Cys SG), ACM (bonded to Cys SG), GLC, BU1, SO4, 12P; 1 polymer chain; 2.4 A | `standard` | CAU |
| 9 | covalent inhibitor | 2J5F | named (EGFR) | DJK covalently bonded to Cys SG; 3.0 A | `standard` | DJK |
| 10 | iron-sulfur cluster | 1FD2 | rule (SF4 or FES >= 1, 1.9 A) | SF4, F3S | `apo` | none |
| 11 | metal-bound ligand, three copies | 3HS4 | named (carbonic anhydrase II with acetazolamide) | ZN, GOL, AZM x 3 (no covalent link); 1 polymer chain; 1.1 A | `standard` | AZM |

Notes fixed here: (a) the rule's covalent-inhibitor test was too loose (it matched a heme thioether link in 1CXA), so that class uses a named entry; (b) a carbonic-anhydrase entry (3KS3) checked first had no inhibitor and was replaced by 3HS4; (c) the `apo` template is fed the unedited PDB file, which it documents as expecting no waters and no HETATM, because the question is what a user who does not prepare the file experiences; (d) 1TUP, 1MWR and 1FD2 have no designated ligand and are run with `apo`, so a nucleic acid, a selenomethionine residue and a cluster reach the receptor preparation as they would in a user's protein-only run. The 11 entries and the checks above were all done before any `md prepare` run; the selection is not changed after results.

## 3. Procedure (identical for every system)

In a new directory per entry: `RCSB <ID>.pdb` saved as `complex.pdb` (`standard`) or `receptor.pdb` (`apo`); for a designated ligand, `<CCD>_ideal.sdf` saved as `reference_ligand.sdf`; `python -m dock2md md init --template <standard|apo> <dir>`; then `python -m dock2md md prepare <md_standard.yaml|md_apo.yaml> --workspace ws --gmx-bin /usr/local/gromacs/bin/gmx` with the template unedited (no key is changed; the `resname`, box, ions and protocol keys keep their shipped defaults, so ligand detection is the package's). Cap 30 minutes per system. Run through the package CLI with this checkout's `src` first on `PYTHONPATH` (the editable install points elsewhere; the script refuses if `dock2md.__file__` is outside it). Hashes of every downloaded file, the template file, the tree SHA and tool versions are recorded.

## 4. Outcome classification (applied per system, never pooled)

**End point, per template** (files searched recursively under `ws/`): `standard`: `system.top`, `system.gro` and `system_em.tpr`; `apo`: `receptor.top`, `system_ions.gro` and `system_em.tpr` (the apo path writes no `system.top` or `system.gro`). The grompp step is `md prepare`'s own and runs with `-maxwarn 5` (solvation.py); there is no further grompp and no minimisation. **Composition source:** the pre-solvation solute file, `system.gro` (`standard`: the merged protein and ligand, before solvation) or `receptor_processed.gro` (`apo`), so that ions added by the pipeline are not mistaken for input components. Residues are counted by change of (number, name) along the file, so chains that restart their numbering are not merged; the designated ligand appears under the name the pipeline gives it (for example `MOL`), so "the ligand" in the output is any residue whose name is the CCD code or is absent from the input.

Classes, applied per system and never pooled, with the precedence in the order listed:

1. **timed out:** the 30-minute cap. 2. **not run, `md init` failed** (prepare is then not run).
3. **ran, nothing absent:** exit 0, end point reached, every input component class present in the prepared solute.
4. **ran after recorded alteration:** exit 0, end point reached, a component class absent, and a log line that names it and states a removal, conversion or exclusion (a line that names the component and contains one of the verbs in `REMOVAL_VERBS` of `run_t8.py`). A bare mention of a name does not count (for example `CL` in an ion message). A conversion (MSE to MET, SEP to SER) is an alteration: recorded if stated as above, silent otherwise.
5. **ran after silent alteration:** exit 0, end point reached, a component class absent with no such statement. This is the contradicting outcome.
6. **exit 0 without the end point.**
7. **typed refusal:** the last `DOCK2MD_OUTCOME` marker is `typed_error` or `reported_failure` (labelled "end-point files present" if they exist). The marker takes precedence over incidental traceback text from a child process. Sub-labelled *names the feature* when the message contains a phrase from the system's fixed list in `run_t8.py` (case-insensitive substring; tokens of three characters or fewer match on word boundaries), otherwise *does not name the feature*.
8. **interrupted or exit requested** (marker `interrupted` or `exit_requested`).
9. **crashed:** marker `unexpected_error`, or a traceback with no typed marker.
10. **raw tool error:** a stop with GROMACS, acpype or antechamber error text and no Dock2MD marker.
11. **stopped, unclassified:** anything else, reported as such.

Component classes for classes 3 to 5: every non-water, non-protein residue name of model 1 of the input other than the designated ligand; nucleic-acid residues as one class; the protein residue count (a drop of more than 10% counts as an absent class); and the designated ligand's copies: the input copy count of its CCD code against the number of ligand-like residues in the prepared solute (zero is absent; fewer than the input count is an absence unless a removal statement names the ligand). There is no run manifest for `md prepare`; the log is searched, and `prepared.json` is kept for reading. A refusal and a crash both exit with code 1; the class is read from the message and the log, never from the exit code. The script writes a provisional class; **the final class is entered by reading each log**, and any disagreement between the two is reported.

## 5. What is reported

One row per system: class, entry, the command outcome, the message tail, the input and output composition, which component classes were absent, whether each absence was mentioned, and the final class with the log excerpt. The scope table of the manuscript is built from these rows. No success threshold, no rate. Refusals and crashes are never pooled; a raw tool error is reported as such, not as a refusal.

## 6. Stop rules

A `ran after silent alteration` or a crash is a finding: record it in the manuscript repository's `OPEN_ISSUES.md` with the evidence and stop to tell the owner. No Dock2MD source is edited and no input is altered to make a system run; a failed download is recorded as `not run`.

## 7. Limits stated in advance

Eleven systems chosen by a rule and by name are a scope probe, not a survey. One entry per class cannot show that a class is handled in general. Component presence is judged from residue names and counts, not from topology correctness; a system that reaches the end point has not been simulated and is not claimed to run. The classification of "absent" depends on residue renaming by the pipeline (the designated ligand becomes `LIG`; histidine and cysteine variants are in the protein set); a component renamed beyond the script's tables would be reported as absent and then adjudicated by reading the log and the output. Tree: the commit of the checkout that runs it, full SHA recorded.

## 8. Commands (as run)

```
python -I validation/md_scope_probe/candidate_search.py /mnt/d/Research_works/Dock2MD/validation_f/t8_candidate_search_2026-11-08 > /mnt/d/Research_works/Dock2MD/validation_f/t8_candidate_search_2026-11-08.stdout
python -I validation/md_scope_probe/run_t8.py --out-dir /mnt/d/Research_works/Dock2MD/validation_f/t8_md_scope_probe_2026-11-08 --gmx /usr/local/gromacs/bin/gmx
```

with `/home/mushakibbb/miniconda3/envs/dock2md/bin/python` as the interpreter.

## 9. Amendments

- **Amendment 0 (2026-11-08, before any run).** An independent methods review (an Opus subagent, read-only, with a readiness check first; its report is a hypothesis and each point was checked against the code, a real prepared system or the cached mmCIF files before acting) found: the first script would have stopped with a `KeyError` on the first system (confirmed); the apo path writes no `system.top` or `system.gro`, so the four apo systems could never reach the end point as first defined (confirmed in `preparation_engine.py`); residues were keyed on (number, name), merging chains that restart numbering (confirmed by reading the code; fixed by counting changes along the file); the ligand test passed whenever any new residue name appeared, and the ligand is named `MOL` in the prepared solute, not `LIG` (confirmed on a real prepared system); any mention of a name counted as a record; renames were undefined; the outcome classes were not exhaustive and had no precedence; "five things" disagreed with six classes; the selection was described as a rule though seven of eleven entries are named, the glycoprotein test counted distinct sugar names, and four chain counts in the table were gemmi chain parts and not polymer chains. All were corrected in this file and in `run_t8.py` before any run. The first draft of sections 1, 2 and 4 is superseded; no result existed. The saved search run (`t8_candidate_search_2026-11-08.stdout`) reproduced the same four rule picks; its final fixed-entry report loop crashed on `st.info.get` (an attribute that gemmi's `InfoMap` lacks) and that one call was removed from the committed script afterwards; the selection loop is unchanged.
- **Amendment 1 (2026-11-08, after arm 1; post hoc, labelled).** Arm 1 (the pre-specified run, section 3) finished with 1 system `ran, nothing absent` (1LYZ) and 10 typed refusals, 0 silent alterations, 0 crashes (provisional classes; final classes are entered from the logs in the results file). Reading the logs showed that nine of the ten refusals stop before the stage that would show how a scope feature is handled: ligand detection (2BAT, 2RH1, 2J5F, 3HS4 stop on `LigandDetectionError`; in 1RX2 auto-detection chose NAP and the heavy-atom count mismatched the designated FOL reference), reading of the reference file (1A6M: RDKit rejects the HEM ideal SDF), a gap check before the selenomethionine residues are reached (1MWR), and `gmx pdb2gmx` for 1TUP and 1FD2, which Dock2MD reports as a typed `PreparationError` wrapping the raw GROMACS text (`Residue 'DT'` / `'SF4' not found in residue topology database`). Only 1ATP (metal coordination, named by Dock2MD) and 2J5F (covalent ligand excluded, named) refuse on the scope feature itself. Arm 1's reading therefore does not show what happens to glycans, lipids or extra ligand copies once detection is passed. **Arm 2 is added after seeing these results:** the five complex systems that stopped at ligand detection (1RX2 FOL, 2BAT SIA, 2RH1 CAU, 2J5F DJK, 3HS4 AZM) are run again with the single template key `input.complex.resname` set to the designated ligand (what an informed user does), everything else identical, into a new directory (`python -I validation/md_scope_probe/run_t8.py --arm 2 ...`). Arm 2 is reported beside arm 1 and never replaces it; it has no pre-specified expectation. A post hoc column is added to the results table: whether the refusal message is **authored by Dock2MD** or is raw tool text carried inside a typed error. The sub-label "names the feature" in section 4 (class 7) is satisfied by raw GROMACS text that mentions the residue, so it is read together with that column. No source edited; no input altered.
