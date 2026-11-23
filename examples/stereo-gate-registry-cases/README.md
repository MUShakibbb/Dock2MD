# Example: twelve deposits whose ligand coordinates carry the other stereoisomer

A runnable demonstration, in under a minute, of what the stereochemistry gate of `dock2md build` (DD-242, DD-217) does with real deposits whose coordinates contradict the declared chemistry.

## What it shows

The Reference-Discrepancy Registry (EV-BENCH-228, `validation/data/manifests/validation_f_population_b_discrepancies.yaml`) holds 138 PDB entries where the wwPDB Chemical Component Dictionary (CCD) ideal chemistry and the deposited coordinates disagree. Twelve of them are genuine stereochemical conflicts that the gate refuses: seven tetrahedral inversions (two of them sulfonium centres of S-adenosylmethionine), four double-bond E/Z flips and one case whose declared elements are geometrically ambiguous. Before DD-242, the tag-based path built all twelve with exit code 0: its oracle compared the chiral tags in memory, which are the reference's own, and not the stereochemistry the output coordinates realise (EV-BENCH-228, built by `d5d0c36`).

`run_example.py` downloads the twelve entries and their CCD ideal files, extracts each deposited ligand, and for each case

1. reads the stereochemistry from the heavy-atom coordinates with RDKit (the CCD graph placed on the deposit, symmetric phosphorus excluded) and compares it with the CCD declaration, and
2. runs the shipped command `dock2md build -l <CCD>_ideal.sdf --mode md` and reports whether the current gate refuses, with the typed error.

Two registry cases that the gate completes are run beside them as controls (the first two in manifest order whose recorded outcome is `completed`), so the table shows the gate does not refuse everything.

Expected output on `origin/main` `e0d450da` (45 s, 14 cases): the coordinate test reads "other stereoisomer" for all twelve, `dock2md build` refuses all twelve (`ChiralInversionError` for the eleven inversions and flips, `StereochemicalAmbiguityError` for 8YP5), and both controls read "as declared" and complete. The refused messages name the inverted atoms recorded in `cases.yaml`.

## What it does not show

- It is **not a re-run of the historical tag-based build**. That build is the pre-DD-242 code (`d5d0c36`); the example runs the current tree. The historical outcome (138 of 138 reported faithful by the tag-based oracle, 11 outputs with the other isomer's coordinates and 1 with neither, all exit 0) is recorded in EV-BENCH-228 and DD-242 and is not recomputed here.
- It is **not a rate**: twelve cases chosen from a registry built to contain conflicts.
- It does not cover axial chirality (allenes, atropisomers), which the gate does not check (DD-242, "Not changed, and limits").
- The coordinate test is one standalone check (RDKit); the independent three-route comparison is in `docs/validation/T4_INDEPENDENT_STEREO_CHECK_RESULTS_2026-11-08.md`.

## Run it

```
python examples/stereo-gate-registry-cases/run_example.py --work-dir <a NEW empty directory>
```

Needs network access (files.rcsb.org), `rdkit`, `gemmi`, `pyyaml`, and `dock2md` on `PATH` (or pass `--dock2md "python -m dock2md"`). The work directory receives the downloads, the extracted inputs, one log per build and `downloads.json` with the URL and SHA-256 of every downloaded file. The script exits 0 when the observed refusals match `cases.yaml` and 1 otherwise; the table is printed either way. It is not run in CI (it needs the network).

PDB coordinate data and CCD ideal files are public (RCSB; wwPDB). If a deposit or a CCD entry is remediated after 2026-11-08 the result for that case can change; compare the hashes in `downloads.json`.
