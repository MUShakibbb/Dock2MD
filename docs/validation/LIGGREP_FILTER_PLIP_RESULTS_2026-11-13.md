# Interaction-based pose filtering against LigGrep, PLIP-defined tests: results, 2026-11-13

Protocol: `LIGGREP_FILTER_PLIP_ADDENDUM_2026-11-13.md` (committed in `2fb56aad` before any output; amended in section 8 in `202249ac`). Generated tables: `LIGGREP_FILTER_PLIP_ANALYSIS_2026-11-13.md`; rows where the tools differ: `LIGGREP_FILTER_PLIP_DISCORDANT_2026-11-13.csv`. Evidence entry: `EV-BENCH-303`. It is the complement of `EV-BENCH-302` (read both).

## Read this first: which way this arm leans

The tests here are the hydrogen bonds **PLIP reports on the crystal complex**, which is Dock2MD's own kind of test (distance, angle and donor or acceptor roles). So this arm favours Dock2MD by construction, as `EV-BENCH-302` favoured LigGrep. Neither gives an accuracy ranking; the two together bracket the question.

## What was run

- **Tree:** Dock2MD `202249ac82a7f0e9ad16c4989252bb0393c974b2` (`origin/main` `1bee854f` plus the protocol, drivers and the driver fix; `src/` unchanged; the driver checked the import path). LigGrep commit `4902aad43e5607fbc8d06a1d122f0309f3c9ffb9` in a scratch clone, run in a throwaway Python 3.10 environment; both deleted afterwards.
- **Data:** the 250 Vina poses of the 32 Astex systems (as `EV-BENCH-301` and `-302`). PLIP found at least one crystal hydrogen bond in 31 systems: 80 tests, 639 (test, pose) rows; 77 tests in 30 systems (612 rows) are usable (see the next section). No insertion-code residue was dropped and every PLIP contact matched a protein atom. The run took 4 minutes.
- **Arms:** Dock2MD `screen --require-features CHAIN:RESNAME_NUM:hydrogen_bond` (D); the residue-only variant, any PLIP interaction at the residue in that pose, read from the same run's `interactions.csv` (Dres); LigGrep with `[#7,#8]` within 3.5 A (primary) or 4.1 A (sensitivity) of the atom PLIP named.

## Tool failure, reported as such

LigGrep could not read any of the 9 poses of `1U4D_DBQ` (Vina writes the macrocycle closure atom types `CG0` and `G0`; LigGrep reports "Could not create RDKit molecule object"). The 27 rows of that system (3 tests) are excluded: 612 of 639 rows are used. Dock2MD handled the same poses. The first run of this arm counted these rows as LigGrep rejections (a driver defect, found by tracing rows whose ligand N/O was 2.8 to 3.3 A from the partner atom); it was superseded and rerun from empty (addendum section 8). The same defect had affected `EV-BENCH-302`; its corrected figures are in `LIGGREP_FILTER_ANALYSIS_CORRECTED_2026-11-13.md` and summarised below.

## Results

**Agreement (rows with the same outcome):** 493 of 612 (81 %) at 3.5 A; 527 of 612 (86 %) at 4.1 A; 480 of 612 (78 %) for the residue-only variant against LigGrep at 3.5 A.

| 3.5 A | LigGrep pass | LigGrep reject |
|---|---|---|
| Dock2MD pass | 214 | 60 |
| Dock2MD reject | 59 | 279 |

**Where they differ** (119 rows at 3.5 A). Dock2MD passes and LigGrep rejects in 60 rows (closest ligand N/O at a median 3.85 A, range 3.51 to 6.18: PLIP accepts donor-acceptor distances up to 4.1 A; at 4.1 A only 9 such rows remain). LigGrep passes and Dock2MD rejects in 59 rows (median 3.10 A, range 2.52 to 3.45); in those poses PLIP reports nothing at the residue in 47 and only other interaction types in 12, so these are close contacts that PLIP did not call a hydrogen bond (the angle and role criteria; not traced further).

**Against the crystal pose** (near-native: RMSD at most 2 A, 96 rows; wrong: above 4 A, 339 rows; 177 intermediate excluded; rows are not independent):

| Requirement | Passes near-native poses | Passes wrong poses |
|---|---|---|
| Dock2MD hydrogen bond | 77 of 96 (80 %; 71 to 87) | 108 of 339 (32 %; 27 to 37) |
| Dock2MD residue only | 81 of 96 (84 %; 76 to 90) | 133 of 339 (39 %; 34 to 45) |
| LigGrep, 3.5 A | 77 of 96 (80 %; 71 to 87) | 107 of 339 (32 %; 27 to 37) |
| LigGrep, 4.1 A | 86 of 96 (90 %; 82 to 94) | 139 of 339 (41 %; 36 to 46) |

## The two arms side by side (descriptive, no ranking)

| | EV-BENCH-302, corrected (tests = crystal N/O within 3.5 A; favours LigGrep) | EV-BENCH-303 (tests = PLIP hydrogen bonds in the crystal; favours Dock2MD) |
|---|---|---|
| Rows used | 998 of 1,043 | 612 of 639 |
| Same outcome, 3.5 A | 72 % | 81 % |
| Dock2MD passes near-native / wrong | 48 % / 26 % | 80 % / 32 % |
| LigGrep 3.5 A passes near-native / wrong | 81 % / 36 % | 80 % / 32 % |

When the test is defined in PLIP's terms the two tools pass near-native poses equally often (80 %) and wrong poses almost equally often (32 %); when it is defined by distance alone LigGrep keeps more of both. So the large difference in `EV-BENCH-302` came largely from what counts as the required contact, not from one tool being generally more permissive or more accurate.

## What this shows and does not show

- **The one difference that is not a matter of definition:** LigGrep could not read any pose of `1U4D_DBQ` (a macrocycle; Vina's closure atom types `CG0` and `G0` make RDKit fail on the PDBQT), while Dock2MD reconstructed and analysed the same 9 poses. It is shown on one system of 32 (also in `EV-BENCH-302`), so it demonstrates that the case exists, not how often it occurs; the usable results are therefore 30 systems and 77 tests.
- Dock2MD's hydrogen-bond requirement and a distance test on the PLIP-named atom agree on about 8 in 10 rows. The disagreements are borderline geometry (distance between 3.5 and 4.1 A one way, close contacts without a hydrogen-bond geometry the other way).
- The residue-only variant is not closer to LigGrep (78 %): it adds poses that touch the residue by another interaction type or at another atom, which LigGrep, asked about the named atom, rejects (the mix of types was not counted).
- **Not shown:** which tool is more accurate; other interaction types; other targets; enrichment; speed. A crystal hydrogen bond lost in a docked pose does not make the pose wrong.
- LigGrep needs the user to name an atom and a distance; Dock2MD needs a residue and optionally an interaction type. That difference in effort was not measured.

## Correction to EV-BENCH-302

Its parser recorded the 45 rows of `1U4D_DBQ` (LigGrep could not read the poses) as LigGrep rejections, and its results text says no row was excluded. Re-analysis of its saved outputs with those rows excluded (`validation/liggrep_comparison/reanalyse_ev302_excluding_unreadable.py`; originals untouched): 998 rows used; same outcome 717 (72 %) at 3.5 A and 723 (72 %) at 4.1 A; both pass 267, only Dock2MD 62, only LigGrep 219, neither 450; pass fractions near-native / wrong: Dock2MD 75/155 (48 %) / 143/547 (26 %), LigGrep 3.5 A 126/155 (81 %) / 199/547 (36 %), LigGrep 4.1 A 140/155 (90 %) / 249/547 (46 %). The conclusions of `EV-BENCH-302` are unchanged.

## Deviations

1. The first full run counted unreadable poses as rejections; fixed and rerun from empty (addendum section 8); the first run is kept at `D:/Research_works/Dock2MD/Claude/liggrep_comparison_plip_2026-11-13_run1_superseded/` and is not data.
2. The residue-only variant reads the package's `interactions.csv` rather than going through `binding_requirements`; it applies the same residue-presence rule.

## Where

`D:/Research_works/Dock2MD/Claude/liggrep_comparison_plip_2026-11-13/` (`results.jsonl`, per-system outputs, `analysis.md`, `discordant.csv`, `driver.log`, `tree_sha.txt`, `liggrep_commit.txt`); corrected EV-BENCH-302 analysis in `D:/Research_works/Dock2MD/Claude/liggrep_comparison_2026-11-12_corrected/`.
