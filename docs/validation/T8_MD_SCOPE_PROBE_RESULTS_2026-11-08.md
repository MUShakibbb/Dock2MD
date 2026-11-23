# T8 MD-side scope probe: results, 2026-11-08

Protocol: `T8_MD_SCOPE_PROBE_PROTOCOL_2026-11-08.md` (pre-specified; committed at `3d24fc94` before arm 1; Amendment 0 before any run; Amendment 1 at `f2e698a4` before arm 2, which is **post hoc**). Preparation only: no `mdrun`, no minimisation, no production MD. Trees: arm 1 at `3d24fc94`, arm 2 at `f2e698a4` (`src/` identical to `origin/main` `e0d450da`, clean). GROMACS 2026.3, Python 3.12.13, RDKit 2026.03.6. Raw logs and workspaces: `D:/Research_works/Dock2MD/validation_f/t8_md_scope_probe_2026-11-08/` and `..._arm2_2026-11-08/`; result files are beside this one (sha256 of arm 1 `41c97f3d...`, arm 2 `0d080433...`). The mechanical counts below are recomputed from the raw files by `validation/md_scope_probe/recompute_t8.py` (22 checks, 0 fail; `T8_RECOMPUTE_OUTPUT_2026-11-08.txt`). The final class of each system was entered by reading its log.

This is a scope table of eleven systems chosen by a rule and by name. It is not a rate and not a survey.

## 1. Headline

Arm 1 (pre-specified, unedited template, 11 systems): 1 ran with nothing absent from the prepared system; 10 typed refusals; 0 ran after silent alteration; 0 crashed; 0 timed out. Arm 2 (post hoc, the five complex systems re-run with `input.complex.resname` set to the designated ligand): 2 ran after recorded alteration, 3 typed refusals, 0 silent alteration, 0 crashed. Across the 16 system runs no input component was dropped without a statement, and nothing crashed. Of the 13 refusals (10 in arm 1, 3 in arm 2), 10 carry a message written by Dock2MD and 3 (1TUP, 1FD2, and 2RH1 in arm 2) carry raw GROMACS text inside a typed error (column "authored by"). Only 3 of the 13 refuse on a scope feature itself: 1ATP (metal coordination) and 2J5F (covalent ligand, in both arms).

## 2. Arm 1 (pre-specified)

| Class | Entry | Final class | Stopped at | Message authored by | Names the scope feature |
|---|---|---|---|---|---|
| apo protein | 1LYZ | ran, nothing absent | end point reached (`receptor.top`, `system_ions.gro`, `system_em.tpr`); input 129 protein residues and 101 crystal waters; prepared solute 129 protein residues and the same 101 waters (the apo path passes crystal waters through `pdb2gmx` and keeps them; the complex path strips them and re-solvates, see arm 2) | - | - |
| heme enzyme | 1A6M | typed refusal (`LigandDetectionError`) | reading the reference file: RDKit rejects the HEM ideal SDF ("explicit valence for atom # 13 O ... greater than permitted") | Dock2MD ("unreadable, or chemically invalid") | no: names the reference file, not the heme |
| two ligands, NADP | 1RX2 | typed refusal (`CoordinateTransferError`) | auto-detection chose NAP; heavy-atom count 32 (FOL reference) against 48 (NAP) | Dock2MD | names the mismatch, not the two-ligand situation |
| phosphorylated residue | 1ATP | typed refusal (`MetalCoordinationError`) | metal site MN E:351 coordinated by the ATP; the nonbonded model cannot represent it | Dock2MD | metal coordination yes; SEP and TPO never reached |
| selenomethionine | 1MWR | typed refusal (`PreparationError`) | 7 gaps where residues are missing (for example chain A LYS 87 to ARG 94) | Dock2MD | gaps yes; MSE never reached |
| glycoprotein | 2BAT | typed refusal (`LigandDetectionError`) | several candidate ligands (sugars, SIA); needs `--ligand-resname` | Dock2MD | names the ambiguity, not the glycans |
| nucleic-acid complex | 1TUP | typed refusal (`PreparationError`) | `gmx pdb2gmx` fails: "Residue 'DT' not found in residue topology database" | **raw GROMACS text in a typed error** | raw text names DT |
| membrane protein | 2RH1 | typed refusal (`LigandDetectionError`) | several candidate ligands (lipids, sugars); needs `--ligand-resname` | Dock2MD | names the ambiguity, not the membrane |
| covalent inhibitor | 2J5F | typed refusal (`LigandDetectionError`) | "DJK excluded (covalently connected to the protein (LINK/CONECT) -- not automatically selected in v1)"; needs `--ligand-resname` | Dock2MD | yes (covalent) |
| iron-sulfur cluster | 1FD2 | typed refusal (`PreparationError`) | `gmx pdb2gmx` fails: "Residue 'SF4' not found in residue topology database" | **raw GROMACS text in a typed error** | raw text names SF4 |
| metal-bound ligand, 3 copies | 3HS4 | typed refusal (`LigandDetectionError`) | three AZM residues; needs `--ligand-resname` | Dock2MD | names the copies, not the metal |

## 3. Arm 2 (post hoc: `input.complex.resname` set to the designated ligand)

| Entry | Final class | What happened | Authored by |
|---|---|---|---|
| 1RX2 (FOL) | ran after recorded alteration | prepared solute holds the 159 protein residues, MN and the ligand (named `MOL`); 153 crystal waters, NAP (48 atoms) and BME stripped, each with an INFO line ("Stripping heteroatom residue NAP A:164 ... not a force-field-supported ion and not parameterized here") | Dock2MD (INFO lines) |
| 2BAT (SIA) | ran after recorded alteration | prepared solute holds the 388 protein residues, the calcium ion and SIA (`MOL`); 116 waters and all 15 glycan residues (7 NAG, 2 BMA, 4 MAN, NGK, FUL) stripped, each with its own INFO line; the glycans were attached to asparagine side chains and the wording does not say so | Dock2MD (INFO lines) |
| 2RH1 (CAU) | typed refusal (`PreparationError`) | `gmx pdb2gmx` fails on an incomplete residue ("Residue 1 named ASP ... the atom CG used in that entry is not found in the input file"); lipids, palmitoylation and the membrane are never reached | **raw GROMACS text in a typed error** |
| 2J5F (DJK) | typed refusal (`LigandAdmissibilityError`) | "'DJK' is covalently connected to the protein (LINK/CONECT to A:CYS:797 ...) -- extracting it would leave a broken bond on the receptor"; suggests a covalent force field or a non-covalent pose | Dock2MD |
| 3HS4 (AZM) | typed refusal (`LigandDetectionError`) | "Ligand residue name 'AZM' matches 3 residues (A:AZM:701, 702, 703) and selecting them all would concatenate them into one chemically-wrong molecule. Specify which one using CHAIN:RESNAME:RESNUM" | Dock2MD |

## 4. What this supports and does not support

Supports: on these eleven inputs, with the shipped templates, `md prepare` did not drop a component without a statement and did not crash; the messages that Dock2MD writes (metal coordination, covalent link, ligand copies, gaps) name their cause and usually a way forward. Where components were removed (waters, NAP, BME, glycans) each removal is a separate INFO line and the prepared solute lacks exactly those components.

Does not support: that MD scope is handled in general. Nine of ten arm-1 refusals stop at ligand detection, reference reading, a gap check or `pdb2gmx`, before the scope feature is handled; selenomethionine (1MWR), phosphorylated residues (1ATP), lipids and membrane (2RH1), DNA and iron-sulfur clusters (1TUP, 1FD2) were not shown to be refused or handled by a scope rule. Three refusals (1TUP, 1FD2, and 2RH1 in arm 2) are raw GROMACS output inside a typed error, which the project's own MD-scope audit already lists as a gap (a typed unsupported-residue check before `pdb2gmx`). The recorded alterations exist only in the console output: `md prepare` writes no run manifest, so a user who does not capture the log has no record of the removals.

Not examined: other silent changes that do not remove a named component (protonation and tautomer choices, terminal capping, rebuilt side chains, altloc selection beyond the logged lines), whether the prepared system is physically sensible, and any system that reached the end point beyond its composition. The 1A6M result also shows that RDKit rejects the CCD ideal SDF of heme, so a heme ligand cannot be supplied that way.

**Observation (not a defect claim):** the two paths treat crystal waters differently. The complex path strips them with a logged statement ("Stripping 153 crystallographic water residue(s) ... re-solvated from scratch"); the apo path, given the unedited PDB file, keeps all of them in the prepared solute without a message, although the apo template documents that it expects a file with no waters and no HETATM. Nothing is dropped silently in either case; the apo result differs from what the template comment says a user should supply.
