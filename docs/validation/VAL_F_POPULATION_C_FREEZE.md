# Validation F Population C: freeze (DD-449)

**Status: FROZEN 2026-10-31, before any Dock2MD build of the cohort.** The commit that adds this file is the pre-data record. The results are a later commit and must not edit this file.

## 1. Why this exists

Population B (`EV-BENCH-222`: 592 built, 5 refused, 3 crashed, no wrong stereoisomer) has three limits for a submission. The stereo fix (DD-242) was written after the cohort exposed the errors and then re-run on the same cohort. The independent check used RDKit. And the 592 were mostly deposits that already matched their CCD definition, because the pool was screened before selection. Population C answers a narrower question on deposits no earlier analysis examined: **when authoritative ligand chemistry is supplied, does `dock2md build --mode md -l <CCD>` ever build a ligand whose stereochemistry differs from the CCD's, and does it refuse a deposit that really is another stereoisomer?**

## 2. Cohort (frozen)

| Item | Value |
|---|---|
| Manifest | `validation/data/manifests/validation_f_population_c_manifest.yaml`, sha256 `6fe14ac33749466731e717900f71ca27bb6ef6ded68c3ab7b7d49bd87be5f197` |
| Window | X-ray entries first released 2026-01-01 up to but excluding 2026-11-01; resolution ≤ 2.5 Å; protein present, no nucleic acid, at least one non-polymer. 5,448 search hits. |
| Ligand gate | largest eligible non-polymer per entry, 150 ≤ MW ≤ 1000 Da, not in Population B's excluded-solvent/ion list: 3,580 |
| Level 1 | PDB id not named in any file under `validation/data/manifests/`, `validation/corpus.yaml` or Population B's cache lists (16,792 id-shaped strings, deliberately over-inclusive): 2,473 |
| Level 2 | CCD id and InChIKey first block not seen in Population A, Population B, the Validation G cohort or the corpus (2,917 CCD ids): 1,642 |
| Level 3 | at most one entry per UniProt id (earliest release, tie-break PDB id): 563 |
| Prefetch | 1,055 files, 0 failed after retries (DD-448) |
| Parity pre-screen (RDKit/Gemmi, independent of Dock2MD) | 449 consistent, 23 discordant, 91 unevaluable |
| Selection | every eligible deposit: both pools are smaller than the requested 500 and 100, so nothing is drawn and the seed (20261031) has no effect |
| **Cohort** | **472 deposits: 449 `consistent`, 23 `discrepant`**; 50 released on or after 2026-09-25 (45 consistent, 5 discrepant) are flagged `post_fix` |

"Fresh" here means *no earlier analysis named or examined the deposit*, not *released after the fix*: 422 of the 472 were released before DD-242 (2026-09-24). The 50 `post_fix` deposits are the strictly post-fix subset and are reported separately.

History, for the record: the first full acquisition, before DD-448, ended with 242 consistent and 13 discordant deposits because 275 of 308 "unevaluable" candidates were transient fetch failures. The selection rules were not changed; only the fetch was made to retry. That first manifest was never committed.

The 91 unevaluable candidates are not in the cohort: 70 with incomplete or ambiguous atoms in the deposit, 16 whose CCD ideal SDF RDKit cannot parse (labelled `CCD_FETCH_FAILED` by the inherited helper although the file downloaded), and 5 bond-assignment failures. **Excluding deposits the independent screen cannot read is a selection limit of this cohort** and is stated wherever the result is quoted.

## 3. Code and environment (frozen)

| File | sha256 |
|---|---|
| `validation/acquire_population_c.py` | `66949cd5bfdf8776315782b8fb584d8c05ae4893de26123cc917f8a68afb1576` |
| `validation/run_population_c.py` | `d3507dc36731f209eb7e9f15cbea78984f312e675fac5cf2a43d23c174fd20d6` |
| `validation/check_deposit_stereoisomer.py` | `eb053fcf3f3cc21077785f6ce889f2789507d1fb21842132c714c46e3c48f2fc` |

`validation/check_deposit_stereo_inchi.py` is pinned by the freeze commit itself (its hash is not written here because the final text was edited while this file was drafted). The run starts only if `git status --porcelain` shows no tracked change under `src/` or `validation/`, and records the commit it ran. The Dock2MD tree under test is `src/` identical to `origin/main` `27c39e1` (`git diff 27c39e1 HEAD -- src` is empty), run with this worktree's `src` first on `PYTHONPATH` (`dock2md 0.4.0`, `dock2md.__file__` inside the worktree). Open Babel 3.1.0 (env `dock2md-ci`) for the InChI check; GROMACS from `/usr/local/gromacs/bin` is on `PATH`.

## 4. Procedure

One unblinded pass of `dock2md build -r <protein.pdb> -d <deposit ligand.sdf> -l <CCD>_ideal.sdf --engine generic --mode md --include-hetatm --overwrite` per deposit (the argument pattern of `rerun_population_b_f0_cli.py`), 900 s timeout, 8 workers. **No retry, repair or replacement** of any system. A host failure (disk full, killed process) resumes from the checkpoint, which never re-runs a system that has a record; any code change after this commit is a recorded deviation.

Each deposit gets exactly one outcome: **success** (exit 0), **refused** (a typed Dock2MD refusal; the reason is kept), or **crashed** (any other non-zero exit, an input fault, or a timeout). Refusals and crashes are never pooled.

## 5. Endpoints (fixed now)

- **D (deposit check, label-independent).** For every deposit, whatever the outcome: `check_deposit_stereoisomer.py` (RDKit) places the CCD graph on the deposited heavy-atom coordinates and reports whether the deposit is the same stereoisomer as the CCD. Differences confined to a symmetric phosphate P are artefacts (DD-217 invariant 4) and do not count.
- **O (output check, non-RDKit).** For every success: `check_deposit_stereo_inchi.py` extracts the `LIG` residue and its CONECT records from the built complex PDB and has Open Babel compute the InChI; its stereo layers (`/b /t /m`) are compared with the wwPDB CCD's own published InChI descriptor. Blind spots: InChI ignores stereo in rings below eight atoms and atropisomers (covered by D); a missing descriptor or an Open Babel failure reads `undetermined` and is counted, not dropped.
- **Primary endpoint (consistent stratum).** The number of successful builds whose output ligand differs in stereo from the CCD by O, over the successful builds, with an exact Clopper-Pearson 95% interval; also over all 449.
- **Secondary endpoints.** In the discrepant stratum (23): refused versus built (a build whose deposit is another stereoisomer by D is a **gate miss**). Over-refusal: refused although D says the deposit matches its CCD. Completion: success, refused and crashed fractions, each with an exact interval, by stratum and for the `post_fix` subset. D and O disagreements are listed one by one and reviewed by hand; both labels are kept and nothing is reclassified silently.
- **No test is run against a confirmatory α.** With zero events among n builds the 95% upper bound is about 3.69/n (0.82% at n = 449).

## 6. How each outcome will be read (fixed now)

- **Zero primary events and zero gate misses:** "on 449 fresh deposits that match their CCD, no successful build changed the ligand's stereochemistry (upper 95% bound x%), and the gate refused the stereoisomer deposits among 23". Limited to deposits the independent pre-screen could parse, to one per UniProt target, and to X-ray structures released in 2026.
- **Any event (O or gate miss):** reported as a finding with the deposit named, filed as its own DD, and **not fixed and re-run within this cohort**. The rate and interval are quoted as measured.
- **Over-refusals or crashes:** reported with their reasons and counts beside the stereo result; a high crash share is not a stereo finding and is not pooled with refusals.
- **`post_fix` subset:** reported on its own; it is the only part that was strictly unavailable to the fix's authors.

## 7. Not done, by design

No Population B evidence, report or manifest is edited. The inherited fetch helpers are not edited (DD-448). The 91 unevaluable deposits are not rescued by changing the screen. No docking, MD or scoring is part of this study.
