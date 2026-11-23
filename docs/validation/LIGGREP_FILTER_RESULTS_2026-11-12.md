# Interaction-based pose filtering, Dock2MD against LigGrep: results, 2026-11-12

> **Erratum, 2026-11-13.** The statement below that no row was excluded is wrong: LigGrep could not read the poses of `1U4D_DBQ` (45 rows) and the parser counted them as rejections. Corrected figures (agreement 72 %, conclusions unchanged) are in `LIGGREP_FILTER_ANALYSIS_CORRECTED_2026-11-13.md` and `EV-BENCH-303`. The original text is kept as written. The PLIP-defined arm listed under "not run" was run as `EV-BENCH-303`.

Protocol: `LIGGREP_FILTER_PROTOCOL_2026-11-12.md`, committed in `9aa5a2ea` before any output. Generated tables: `LIGGREP_FILTER_ANALYSIS_2026-11-12.md`; rows where the tools differ: `LIGGREP_FILTER_DISCORDANT_2026-11-12.csv`. Evidence entry: `EV-BENCH-302`.

## Read this first: how the tests were defined

The 132 tests (receptor residues with an N or O atom within 3.5 A of a ligand N or O in the crystal complex) were chosen to be tool-neutral. In hindsight the rule **is LigGrep's own kind of test** (a ligand N or O within a distance of a receptor atom), whereas Dock2MD is asked a different question (does the pose form a **hydrogen bond** with the residue, by PLIP's distance, angle and donor/acceptor criteria). A crystal N/O pair within 3.5 A is not always a hydrogen bond (two acceptors, for example). So the "behaviour against the crystal" figures below favour LigGrep by construction, and they must not be read as a measure of which tool is more accurate. A complementary analysis with tests defined by PLIP on the crystal complex would favour the other tool; it was not run (see the end).

## What was run

- **Tree:** Dock2MD at `841caa99971b7fd5f529da79ada9f43a2d48841b` (`origin/main` plus the protocol and driver; `src/` unchanged); the driver checked the import path. LigGrep 1.0.0 at commit `4902aad43e5607fbc8d06a1d122f0309f3c9ffb9` (cloned into a scratch folder, not installed), run in a throwaway Python 3.10 environment with RDKit 2026.03.6, NumPy 2.2.6 and SciPy 1.15.2, because LigGrep's bundled `six` fails on Python 3.12. The clone and the environment were deleted after the study.
- **Data:** the 250 Vina poses of the 32 Astex systems (P1 of the docked-pose study); 132 tests, 1,043 (test, pose) rows; run 15:11 to 15:36 UTC (25 minutes). No row was excluded.
- **Arms:** Dock2MD `screen --require-features CHAIN:RESNAME_NUM:hydrogen_bond`, read per pose; LigGrep with `[#7,#8]` within 3.5 A (primary) or 4.1 A (sensitivity) of the named receptor atom, a test passing if any partner atom passes.

## Results

**Agreement (rows with the same outcome):** 743 of 1,043 (71 %) at 3.5 A, 749 of 1,043 (72 %) at 4.1 A.

| 3.5 A | LigGrep pass | LigGrep reject |
|---|---|---|
| Dock2MD pass | 267 | 81 |
| Dock2MD reject | 219 | 476 |

**Where they differ.** Dock2MD is the stricter tool: it rejected 219 rows that LigGrep passed, and the closest ligand N/O in those rows lay at a median 3.05 A from the partner atom (range 2.42 to 3.49), that is a close contact that PLIP did not call a hydrogen bond. The cause was not traced further (angle or donor and acceptor roles are the likely reasons). Dock2MD passed 81 rows that LigGrep rejected at 3.5 A (median closest N/O 3.84 A, since PLIP accepts longer donor-acceptor distances); at 4.1 A only 28 such rows remain.

**Against the crystal pose** (near-native: RMSD at most 2 A, 155 rows; wrong: above 4 A, 587 rows; 301 intermediate rows excluded; rows are not independent):

| Tool | Passes near-native poses | Passes wrong poses |
|---|---|---|
| Dock2MD | 75 of 155 (48 %; 41 to 56) | 161 of 587 (27 %; 24 to 31) |
| LigGrep, 3.5 A | 126 of 155 (81 %; 74 to 87) | 199 of 587 (34 %; 30 to 38) |
| LigGrep, 4.1 A | 140 of 155 (90 %; 85 to 94) | 249 of 587 (42 %; 38 to 46) |

Per test, Dock2MD passed no pose in 34 of 132 tests and LigGrep (3.5 A) in 10.

## What this shows and does not show

- The two tools **encode different notions** of a required interaction. LigGrep's is a proximity test on named atoms; Dock2MD's is a typed hydrogen bond with a residue, judged by PLIP. On the same poses they agree on about 7 in 10 rows, and Dock2MD is the stricter.
- It **does not show that either tool is more accurate.** The tests favour LigGrep (above). Under this measure LigGrep keeps more near-native poses (81 to 90 % against 48 %) and also passes more wrong ones (34 to 42 % against 27 %); the gap between the two pass fractions is larger for LigGrep (47 to 48 points) than for Dock2MD (21 points), but that comparison inherits the bias.
- **Differences in what a user must write,** not measured here: LigGrep needs an atom name and a distance per filter and has no typed interactions (hydrogen bond, salt bridge, pi stacking, hydrophobic); Dock2MD needs a residue and optionally an interaction type, and judges the type by PLIP.
- **Not covered:** interaction types other than hydrogen bonds; other targets; enrichment; speed.

## Deviations and what was not done

1. The driver's first parser counted LigGrep's rejected poses as passes (LigGrep lists both); found by the smoke test on `1VCJ_IBA` and fixed before the study (`841caa99`).
2. **Not run, proposed:** the same comparison with tests defined by PLIP on the crystal complex (receptor residues with a PLIP hydrogen bond to the crystal ligand), which would define the tests in Dock2MD's terms and complete the two-sided picture. About 1 to 2 hours.

## Where

`D:/Research_works/Dock2MD/Claude/liggrep_comparison_2026-11-12/` (`results.jsonl`, per-system outputs, `analysis.md`, `discordant.csv`, `driver.log`).
