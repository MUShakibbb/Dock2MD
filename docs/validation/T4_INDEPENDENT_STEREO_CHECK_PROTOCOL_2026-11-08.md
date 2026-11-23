# T4 independent stereo check: protocol, 2026-11-08

**Status: pre-specified (Lane 3), draft until committed.** This file and the scripts in `validation/independent_stereo_check/` are committed, and their commit SHA recorded in the results file, before the first run of the gated builds or of the routes on any real case. "Pre-specified", not "pre-registered": there is no public pre-data record. **Amendment 0 (2026-11-08, before any real run) revised sections 3, 5, 6, 7 and 11 after an independent methods review of the first draft** (section 11). Amendments are listed in section 11 with their dates; any analysis added after results exist is labelled post hoc.

**What the author had read before writing this file.** The DD-242 registry rerun report (which 12 of 138 cases the gate refuses, and why), the text of EV-BENCH-228 and EV-BENCH-279, and the Population C report (6 stereoisomer deposits refused, 9 phosphate-only successes). No output of any route below had been produced, and the gated build of section 4 had not been run on the current tree.

## 1. Question and claim

A reviewer may ask whether a standalone check, run by a user with off-the-shelf tools, flags the same cases that Dock2MD's geometry gate refuses. The question is whether the coordinates of a ligand realise the stereochemistry that the declared chemistry (the wwPDB CCD ideal SDF) states, and the comparison is with Dock2MD's recorded decision on the same case.

This is a **concordance study**. It is not an estimate of how often stereochemistry is wrong in the PDB and it is not a test of Dock2MD against ground truth: membership of the genuine set is defined (section 3) by Dock2MD's own refusals, partly cross-checked by an earlier RDKit deposit check of the same family as route R1. Any agreement of R1 with that set is therefore not independent evidence; R2 and R3 add independent software; the three routes still share the declared chemistry (the CCD ideal) as reference. The result bears on one sentence of the paper: what a standalone check does and does not add.

## 2. Subjects and artifacts

Every subject is evaluated against the **declared chemistry of its own case**: the CCD ideal SDF read in the original study (`validation_f/ccd/cache` for the registry, `validation_f_c/ccd/cache` for Population C).

| Population | Cases | Artifacts evaluated per case |
|---|---|---|
| Registry (EV-BENCH-228, manifest `validation_f_population_b_discrepancies.yaml`) | all 138 | `deposit`: the deposited ligand coordinates (`<sys>_ligand.sdf`); `tagbased_pdb`: the `LIG` residue of the complex PDB written by the tag-based build of 2026-09-10 (`d5d0c36`, before DD-242); `tagbased_sdf`: the SDF the registry runner wrote from the same build; `gated_pdb`: the `LIG` residue of the complex PDB written by the geometry-gated build re-run on the tree named in section 4 (absent where the build refuses) |
| Population C (EV-BENCH-279, manifest sha256 `6fe14ac3...`) | all 472 | `deposit`; `gated_pdb_frozen_pass`: the `LIG` residue of the complex PDB written by the frozen pass (`27c39e1`) where it succeeded |

The user-facing output of `dock2md build` is the complex PDB, so `tagbased_pdb` and `gated_pdb` are the primary output artifacts; `tagbased_sdf` is secondary (it is what the original oracle measured). The frozen directories are read only; nothing in them is written, moved or regenerated.

## 3. Case sets (fixed here, before any route runs)

- **Genuine registry set (12):** registry cases whose recorded DD-242 rerun outcome (`f0_build` in `validation_f_discrepancy_registry_rerun_dd242.json`) is `refused_inversion_DD242` (7), `refused_ez_flip_DD242` (4) or `refused_ambiguous` (1: 8YP5_1FM). 7WG0_MNH (`refused_metal_DD040`) is not a stereo refusal and belongs to the other cases.
- **Genuine Population C set (6):** frozen status `refused` with reason `stereo_inversion` in `val_f_population_c_report.json`.
- **Other cases:** every other case of each population. Among them, 125 registry cases completed on the DD-242 rerun and 453 Population C cases succeeded; 9 of the latter differ from their CCD only at a symmetric phosphorus centre (DD-217 invariant 4) A phosphorus centre is not expected to be flagged: R2 and R3 (InChI) treat such a phosphorus as non-stereogenic, and R1 may report `mapping_dependent` there because which terminal oxygen carries the double bond is not observable from coordinates. No outcome is predicted for these 9; they are listed as they come.

## 4. Gated build (arm B)

The 138 registry cases are built again by `dock2md build` on the tree measured (recorded as a full SHA in the results; the working tree must be clean for `src`), through the package CLI as `python -m dock2md build -r <protein> -d <deposit ligand> -l <CCD ideal> --engine generic --mode md --include-hetatm --overwrite -o <dir>`, the command recorded in the DD-242 rerun. Inputs are copied from the frozen registry directory to a new directory. Timeout 120 s per case; 8 workers. Each run is classified from its own output as `completed`, `refused_typed`, `crashed` or `unclassified` (never from the exit code alone; the `classify` function of `run_gated_builds.py`). The re-run is reported beside, never instead of, the DD-242 rerun.

## 5. Routes (identical preprocessing for all)

All hydrogens are removed before any route, with `RemoveAllHs` (`RemoveHs` keeps stereo-defining hydrogens such as an imine H). The pre-DD-375 outputs carry hydrogens in the frame of the reference conformer, which would make a route flag them for a reason unrelated to the declared stereochemistry. The CCD graph (bond orders and charges as declared) is placed on the heavy-atom coordinates of the artifact by a substructure match on element and connectivity only, up to 4096 matches; a cap hit is recorded per subject. R1 runs on every match; R2 and R3 run on one representative of each distinct R1 outcome. A route's verdict is the common verdict over those representatives; if they differ the verdict is `mapping_dependent`, which means the stereo element cannot be observed from heavy-atom coordinates under this placement design, and it is reported as its own class, never as a pass or a flag.

**Verdict vocabulary (all routes):** `same`; `stereo_differs` (at least one declared element definitely inverted, or an InChI stereo layer present on both sides with different content); `undetermined` (a declared element cannot be read, near-planar, or a stereo layer present on one side only, and nothing is definitely inverted); `mapping_dependent`; `not_assessable` (no graph placement, or the non-stereo InChI layers differ); `route_error` (an exception). Only `stereo_differs` counts as a flag. R2 note observed in the instrument controls: PoseBusters perceives stereo on a hydrogen-added copy and can give an arbitrary `stereo_differs` for an exactly planar centre, so near-planar cases are read through R1 and R3 and R2's verdict is reported as recorded.

- **R1, RDKit:** stereo perceived from the 3D coordinates; canonical isomeric SMILES of the placed molecule compared with the CCD ideal read the same way. a definite inversion is a declared R or S centre whose label differs, or a declared double bond whose label differs, between the CCD ideal and the placed molecule (new CIP labeler).
- **R2, PoseBusters 0.6.5:** the `identity` module with the options of PoseBusters' own `redock` configuration (`inchi_options="w"`), on the same two molecules; `stereo_dbond` or `stereo_tetrahedral` false with formula and connection layers equal means `stereo_differs`. PoseBusters neutralises both molecules and assigns stereo from the 3D coordinates through RDKit, so R1 and R2 share RDKit's perception from coordinates.
- **R3, Open Babel (build named in the results, declared conda 3.1.1 which reports 3.1.0):** standard InChI of a heavy-atom 3D SDF; the `/b`, `/t` and `/m` layers compared with those of the CCD ideal, with `/c` and `/h` equal. This route perceives stereo with a different implementation and is the one used by the frozen Population C output check.

Verdicts other than `same` and `stereo_differs` are reported separately and are never pooled with either. No atom is masked in the primary analysis (phosphorus, sulfur and all other centres are judged as the routes judge them).

## 6. Instrument controls (run first, results kept)

`tests/unit/test_independent_stereo_routes.py` builds synthetic molecules and writes them to SDF and PDB files that are read back through the study's own readers. Each route must pass an identical copy and flag a mirror image (alanine), an E/Z flip (crotonic acid) and a sulfonium inversion; must never flag an identical phosphodiester; must place an imine without its stereo-defining hydrogen; must report a different constitution as not assessable; R1 and R3 must report a flattened centre as `undetermined`; and a centre that only bond orders distinguish must not be flagged or passed. All eleven tests (ten at Amendment 0; the aromatic N-H control was added by Amendment 1) must pass before any real case runs; the output is saved in the results directory. A route that fails a control is not used until the defect is understood and recorded as an amendment.

## 7. Endpoints and reading rules (fixed before running)

**Primary.** For each route and each of the two sets of artifacts `deposit` and the output artifact (`tagbased_pdb` for the registry, `gated_pdb_frozen_pass` for Population C when the case built), the number of genuine-set cases the route flags (`stereo_differs`) of the number evaluated, with the exact (Clopper-Pearson) 95% interval. The 6 Population C genuine cases were refused by the gate, so they have no output artifact; they are judged on `deposit` only.

**Secondary.** For each route and artifact: the verdict counts over the other cases, split by Dock2MD's recorded decision (completed or succeeded, refused for another reason, crashed). Flags on cases Dock2MD completed are **route-only flags**; cases Dock2MD refuses and a route passes are **gate-only refusals**. All are listed by name.

**Reading rules.**
- *Supports "a standalone check catches the same cases"* for a route: it returns `stereo_differs` on all 18 genuine cases on `deposit` (18 of 18; exact lower bound 0.815) and has no route-only flag whose cause class is `other` (below).
- *Cause classes of a route-only flag, assigned mechanically by the script and fixed here:* `phosphorus_only` (every definite difference R1 reports is at a phosphorus tetrahedral centre), `no_r1_detail` (R1 did not flag, so only R2 or R3 did), `other` (anything else). `phosphorus_only` is a known artefact class (DD-217 invariant 4); `no_r1_detail` and `other` are **unexplained** and reported as differences with the case names, not explained away.
- *Reported as a difference*, not tuned: any genuine case on which a route gives a verdict other than `stereo_differs` (a gate-only refusal when the verdict is `same`; a separate named class when it is `undetermined`, `mapping_dependent`, `not_assessable` or `route_error`), and every unexplained route-only flag.
- A route is never re-run with a changed rule after its output has been seen. A change is an amendment with a new, separately labelled run; both are reported.
- The numbers are counts of cases. They are not a miss rate or a false-flag rate of either tool in general.

## 8. Controls beyond the instrument

The other cases are the control: with 125 completed registry builds and 453 successful Population C builds, a route that flags nearly everything would agree with the 18 but would not answer the question. The route-only flag counts in section 7 are therefore reported with their denominators and the named cases.

## 9. Provenance recorded in the results

Tree SHA of the scripts and of the measured `src`; Python, RDKit, PoseBusters and Open Babel versions and the `obabel` path; SHA-256 of the manifests, the two source reports, the scripts, the gated-build results file and every artifact file read; wall time; worker errors (none may be dropped; a partial run writes no summary).

## 10. Commands (as run)

```
python -m pytest tests/unit/test_independent_stereo_routes.py -p no:cacheprovider -q
python -I validation/independent_stereo_check/run_gated_builds.py --out-dir /mnt/d/Research_works/Dock2MD/validation_f/t4_gated_builds_2026-11-08 --workers 8
python -I validation/independent_stereo_check/run_t4.py --out-dir /mnt/d/Research_works/Dock2MD/validation_f/t4_independent_stereo_2026-11-08 --gated-dir /mnt/d/Research_works/Dock2MD/validation_f/t4_gated_builds_2026-11-08 --obabel /home/mushakibbb/miniconda3/envs/dock2md/bin/obabel --workers 8
```

with `/home/mushakibbb/miniconda3/envs/dock2md/bin/python` as the interpreter and `PYTHONNOUSERSITE=1`. The editable install of `dock2md` points at another checkout, so `run_gated_builds.py` puts this checkout's `src` first and refuses to run if `dock2md.__file__` is outside it.

## 11. Limits stated in advance, and amendments

- Concordance with Dock2MD's gate on cases the gate was built from is not an independent test of the gate; it shows whether off-the-shelf tools agree.
- The placement of the declared graph on coordinates (element and connectivity) is the same design as the gate's own, so a blind spot that comes from placement is shared and invisible here; such centres surface as `mapping_dependent`. The gate also picks the best placement while these routes require agreement over placements, so some disagreements will reflect that rule difference and not stereo perception.
- On `gated_pdb_frozen_pass`, R3 repeats the frozen Population C output check (Open Babel InChI), and R1 repeats the family of the earlier deposit check; agreement there is not new evidence.
- R1 and R2 share RDKit's stereo perception from coordinates; R3 does not.
- The declared chemistry is the CCD ideal for every route. A deposit whose true ligand differs from its CCD entry is outside the question.
- N is small for the genuine set (18). Intervals are wide and are reported.
- Artifacts with hydrogens in the reference-conformer frame (pre-DD-375) are handled by heavy-atom evaluation; the hydrogens themselves are not examined here.

Amendments:
- **Amendment 0 (2026-11-08, before any real run; no route had been run on a real case and the gated build had not been run).** An independent methods review (an Opus subagent, read-only, with synthetic tests; its report is a hypothesis and each point below was checked against the code or a synthetic run before acting) found: `RemoveHs` keeps stereo-defining hydrogens (confirmed on an imine: now `RemoveAllHs`); a 64-match cap made R1 depend on atom order (cap raised to 4096, recorded, grouped evaluation); a missing InChI stereo layer was counted as a flag (split into `undetermined`); a route exception was pooled with mapping ambiguity (now `route_error`); the summary pooled all non-genuine cases and did not name route-only flags (now split by Dock2MD decision class, flags named and cause-classed); the gated runner classed exit 0 without an output as completed and a timeout as a crash (now `completed_no_output`, `timed_out`) and used a gated output whatever the build's class (now only `completed`); the instrument controls did not exercise the file readers (rewritten, ten tests); and the expectation that phosphorus-only cases are flagged did not match the routes' behaviour (removed). The first draft's wording of sections 3, 5, 6, 7 and 11 is superseded; no result existed.
- **Amendment 1 (2026-11-08, after run 1; labelled, both runs reported).** Run 1 (`t4_independent_stereo_2026-11-08`, scripts at `8d1a9c93`, 610 subjects, no worker error) returned `route_error` for R3 on 40 of 125 completed registry cases and 329 of 453 successful Population C cases, and `not_assessable` for R2 on 8 registry cases. Cause, reproduced on DIH: `read_ccd_ideal` removed hydrogens with `RemoveAllHs(sanitize=False)`, which leaves aromatic N-H atoms that cannot be kekulised, so SDF writing (R3) and InChI generation (R2) failed. This is a defect of the instrument, not a finding about any tool; the ten controls did not contain an aromatic N-H. Fix: `RemoveAllHs(sanitize=True)` on the CCD ideal only; no verdict rule changed. One control added (indole-type N-H, identical copy and mirror image). **Run 2** repeats the whole of section 10's third command into `t4_independent_stereo_2026-11-08_run2` on the amended scripts, on the same gated-build directory. Run 1 stays on record and is reported beside run 2; where they differ the difference is the instrument defect and is stated, and run 2 is the result of record for R2 and R3, with R1's verdicts compared between runs to show the change did not touch them (R1 is expected unchanged except where sanitised reference changes CIP perception; any change is listed).
- **Correction to Amendment 1 (2026-11-08, after run 2).** Amendment 1 said the aromatic N-H defect also caused R2's `not_assessable` verdicts on 8 registry cases and that R2 failed on InChI generation for that reason. That was wrong. R2 returned `not_assessable` ("InChI could not be generated for one molecule") on the same 8 deposit subjects in both runs (`7WG0_MNH`, `8R2Z_XR9`, `8R30_XR3`, `9MAS_A1ENM`, `9MB4_A1ENL`, `9SY9_A1JTU`, `9TN7_SRM`, `9UBE_A1EOX`), so R2's verdicts did not change between runs; the defect affected R3 (`route_error`) and, through atom typing of the sanitised reference, six R1 deposit verdicts. The cause of R2's 8 is not investigated here.
