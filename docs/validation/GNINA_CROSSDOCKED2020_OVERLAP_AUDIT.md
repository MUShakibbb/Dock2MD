# GNINA / CrossDocked2020 receptor-overlap audit — complete count

**Status: read-only investigation. No GNINA/docking/D0-D4 rerun. No
`ranking.py`, CSCS, DD-197/DD-198, or frozen-ranking-data modification.
No VM started. Only public-dataset inspection.**

## Provenance and scope of this document

This audit **supersedes the "≥11/21 confirmed" figure** from a prior
investigation (`gnina_dekois2_leakage_investigation.md`, 2026-08-27,
external to this repository), which correctly identified the underlying
concern -- possible structural-familiarity overlap between GNINA's CNN
training data and this project's 21 real DEKOIS benchmark targets -- but
searched the real CrossDocked2020 receptor-set-id file
(`crossdocked_set_ids.txt`, `gnina/models`, GitHub) by **gene-symbol
header text** (e.g. searching for `MAPK14_HUMAN`), which does not match
the file's real UniProt-mnemonic-based header convention (e.g. MAPK14's
real mnemonic is `MK14_HUMAN`, not `MAPK14_HUMAN`; the glucocorticoid
receptor NR3C1's is `GCR_HUMAN`, not `NR3C1_HUMAN`). That mismatch caused
4 of the 21 targets to be misclassified as "unconfirmed" when they are, in
fact, present in the same file the prior investigation already had open.

This audit re-examines the **same, already-public, already-identified
file** with two corrections: exact PDB-ID token search (catches a target's
receptor appearing under a related/paralog header, not just its "own"
header) and UniProt-mnemonic-corrected protein-identity search for the
remainder. No new dataset was needed; the 3.7 GB full CrossDocked2020
v1.3 tarball was checked for feasibility and found impractical for this
scope (confirmed via a real `HEAD` request: `Content-Length:
3732736912`) and was not downloaded.

## Method

**Source**: `crossdocked_set_ids.txt`
(`https://raw.githubusercontent.com/gnina/models/master/data/CrossDocked2020/crossdocked_set_ids.txt`,
downloaded fresh for this audit, 5,844 lines). Real format, confirmed by
direct inspection: header lines `--<UniProt_mnemonic>_<residue_range>_<n>--`
followed by a comma-separated list of real PDB IDs (each optionally
suffixed `:<3-letter ligand code>`) grouped into that pocket/protein's
cross-docking set.

**Step 1 -- exact PDB-ID match.** Every one of the 21 real target PDB IDs
(`EXPANDED_CANDIDATE_POOL.json`; the same IDs the prior investigation's
own Section 5 table used) was searched as an exact, word-bounded,
case-insensitive 4-character token against the full file content.

**Step 2 -- protein-identity match, corrected mnemonics.** For the 4
targets not found by exact PDB ID (thrombin, p38-alpha, gr, hiv1pr), the
*correct* UniProt mnemonic for each protein was looked up independently
(not assumed) and searched as header text: `THRB_HUMAN` (thrombin/F2),
`MK14_HUMAN` (p38-alpha/MAPK14), `GCR_HUMAN` (gr/NR3C1),
`POL_HV1*` (hiv1pr -- HIV-1 protease is the catalytic domain of the Gag-Pol
polyprotein, hence keyed under `POL_HV1<strain>`, not a standalone
mnemonic). Each match's residue range was cross-checked against the
real, known domain boundaries of that protein to rule out a spurious
substring hit (e.g. `THRB_HUMAN_364_622` -- residues 364-622 of full-length
prothrombin/F2 is exactly the mature thrombin catalytic domain, not a
coincidental match).

## Result

**21 of 21 real DEKOIS benchmark targets show confirmed protein-level
presence** in CrossDocked2020's real receptor-set pool -- a complete
count, not a lower bound.

| Target | Target PDB | Exact-PDB-ID match | Protein-level match (if not exact) |
|---|---|---|---|
| cox2 | 1CX2 | **Yes** | -- |
| alr2 | 1AH3 | **Yes** | -- |
| bcl2 | 2W3L | **Yes** | -- |
| er-beta | 3OLL | **Yes** | -- |
| erbb2 | 3PP0 | **Yes** | -- |
| hmgr | 1HW8 | **Yes** | -- |
| igf1r | 3NW7 | **Yes** | -- |
| itk | 3MJ1 | **Yes** | -- |
| jnk2 | 3NPC | **Yes** | -- |
| mdm2 | 3LBK | **Yes** | -- |
| parp-1 | 3L3M | **Yes** | -- |
| pde5 | 1XP0 | **Yes** | -- |
| pnp | 1B8O | **Yes** | -- |
| prkcq | 1XJD | **Yes** | -- |
| pygl-out | 3DDS | **Yes** | -- |
| rock-1 | 3V8S | **Yes** | -- |
| vegfr1 | 3HNG | **Yes** | -- |
| thrombin | 3RM2 | No | **Yes** -- `THRB_HUMAN_364_622` (2 headers, 30+ other PDB entries of the same protein; 3RM2 itself not among them) |
| p38-alpha | 1OUK | No | **Yes** -- `MK14_HUMAN_1_360` |
| gr | 1NHZ | No | **Yes** -- `GCR_HUMAN_507_777` |
| hiv1pr | 3NU3 | No | **Yes** -- `POL_HV1B1_1211_1371_catalytic_0` and related `POL_HV1*` headers (HIV-1 protease domain) |

**17/21 at exact-PDB-structure level** (the identical crystal structure
this campaign used for docking appears as a real CrossDocked2020
receptor). **4/21 (thrombin, p38-alpha, gr, hiv1pr) at protein level
only** -- confirmed via a different real crystal structure of the exact
same protein; the campaign's own specific PDB entry was checked against
each matching header's PDB list directly and does not itself appear
there.

## What this does and does not establish

**Does establish**: every one of the 21 real target proteins in this
benchmark has at least one real crystal structure represented in
CrossDocked2020's receptor pool -- the dataset GNINA's shipped default CNN
ensemble is trained on. This is a complete count from the same public,
already-identified source file, not an extrapolation.

**Does not establish** (the same limits the prior investigation already
stated, still true here): whether every one of these 21 structures'
specific *complexes* survived CrossDocked2020's later pose-selection/
downsampling into the actual `types` files used for the final training
run (the raw ~3.7 GB / 52-million-file release is a superset of what was
actually trained on, per the dataset's own README: *"this is a superset to
what was used in the paper"*); and whether ReDocked2020 (a second real
GNINA training resource, not audited here) adds further structures beyond
what CrossDocked2020 alone already fully covers. Neither open point
changes the headline count -- both would only ever narrow an already-real
"present in the receptor pool" finding, never invalidate it, and neither
requires a D0-D4 rerun to act on (per the same reasoning the prior
investigation already gave and this audit does not revisit).

**Still true, unchanged from the prior investigation**: this is
**structural/protein-level familiarity, not DEKOIS2 active/decoy label
leakage.** CrossDocked2020/ReDocked2020 are built from PDBbind/Pocketome
structures and do not carry DEKOIS2's curated active/decoy label pairs;
no primary source lists DEKOIS2 as a GNINA training set. **D2-vs-D0
remains completely unaffected** -- neither arm uses GNINA.

## Implication for the manuscript, revised

The prior investigation's proposed limitations paragraph is scientifically
sound in structure but must be corrected numerically. Given a complete
21/21 protein-level count (not a partial, uncertain one), the caveat on
D1/D3/D4's interpretation is **stronger, not merely more precise**: every
target in the benchmark, not just a majority-but-uncertain subset, carries
this confound. This does not change any D0-D4 statistical result and does
not justify a rerun -- it changes how confidently "CNNscore alone was the
strongest arm" can be asserted as a *generalization* claim, which is
precisely the caveat a Limitations section exists to carry.

## Files inspected (read-only)

- `https://raw.githubusercontent.com/gnina/models/master/data/CrossDocked2020/crossdocked_set_ids.txt`
  (downloaded fresh, 5,844 lines, this audit)
- `https://raw.githubusercontent.com/gnina/models/master/data/CrossDocked2020/README.md`
  (downloaded fresh, confirms raw-data superset relationship, types-file
  role, and the 3.7 GB types-tarball size checked via a real `HEAD`
  request, not downloaded)
- `C:\Users\DELL\WorkBuddy AI\2026-08-22-16-41-10\gnina_dekois2_leakage_investigation.md`
  (external prior investigation, read for its Section 5 target-PDB table
  and methodology; its conclusion is corrected here, not discarded --
  its non-leakage / no-rerun / D2-vs-D0-unaffected findings all stand)

No frozen validation data, DD-197/DD-198, `ranking.py`, CSCS, or any
`docs/manuscript/*` file was modified in producing this document.
