# MOL2 Reference Stereochemistry Gate Validation: Protocol (2026-11-18)

**Status: pre-specified (Lane 3), locked by commit before any `.mol2` conversion or `dock2md build` output directory exists.**
**Target source tree:** `origin/main` `fb87691f415bcbb6f08c0b6706cc4ca17de4d81e` (`src/` identical to `v0.5.0` RC `6d2b94f283eb90c2096c3a415abf8de9fab732ae`). **Zero `src/` edits.**

---

## 1. Motivation & Claim Addressed

`DD-479` (PR #554) fixed a real silent bypass in `CoordinateTransfer`: because `LigandParser._parse_mol2` leaves `Ligand.rdkit_mol = None` and returns only parsed atoms and Tripos bond types, `RDKitTopologyExtractor.to_rdkit()` returned a sanitized molecule without chiral tags, causing `_verify_declared_stereochemistry` to return early and accept stereochemically inverted poses when the reference ligand was supplied as `.mol2` instead of `.sdf`. `DD-479` added `Chem.AssignStereochemistryFrom3D(molecule)` before coordinate transfer.

Prior to this study, `DD-479` was covered only by synthetic unit tests (`tests/unit/test_dd479_mol2_reference_stereo.py`), not by a real crystallographic cohort study (Manuscript Limitation `L48`, Call B item `B1-3`). This study evaluates `dock2md build` with `.mol2` reference inputs across the full `138`-entry Discrepancy Registry cohort (`validation_f_population_b_discrepancies.yaml`).

---

## 2. Cohort & Baseline

- **Cohort:** All `138` entries in `validation/data/manifests/validation_f_population_b_discrepancies.yaml` (`REG_DIR=/mnt/d/Research_works/Dock2MD/validation_f/discrepancy_registry`, `REG_CCD=/mnt/d/Research_works/Dock2MD/benchmark_data/validation_f/ccd/cache`).
- **Paired `.sdf` Baseline on the Same Tree (`6d2b94f2`):** Executed into `<ROOT>/n1_mol2/t4_gated_sdf` via `validation/independent_stereo_check/run_gated_builds.py` (while `.mol2` references run into `<ROOT>/n1_mol2/mol2`, keeping both `--out-dir` targets disjoint so neither refuses non-empty outputs; R1's `t4` then reuses `<ROOT>/n1_mol2/t4_gated_sdf`). Recall that on post-`DD-375` code (`EV-BENCH-293`), the `.sdf` baseline on `138` entries produces **`117` completed** and **`21` typed refusals**:
  - `12` genuine stereoisomer conflicts (`REG_GENUINE_CLASSES = {"refused_inversion_DD242", "refused_ez_flip_DD242", "refused_ambiguous"}` in `validation_f_discrepancy_registry_rerun_dd242.json`: `7` tetrahedral inversions, `4` E/Z flips, `1` `8YP5_1FM` planar/ambiguous);
  - `1` metal-only/unsupported-atom refusal (`7WG0_MNH`);
  - `8` post-`DD-375` hydrogen-placement refusals (`HydrogenGeometryError` / related typed errors).
- **Important Baseline Distinction:** Do **not** assume `12` refused / `126` completed — post-`DD-375` `.sdf` expects `21` typed refusals / `117` completed, and `.mol2` reference parsing uses Tripos atom/bond serialization rather than RDKit SDF sanitization, so every `.sdf` vs `.mol2` difference is itemized and diagnosed rather than pooled.

---

## 3. Experimental Design & Independent Converter Gate

All work runs sequentially on `PYTHONPATH=<WT>/src`, `PYTHONNOUSERSITE=1` (without Python `-I`), verifying `dock2md.__file__` resolves inside `<WT>/src`.

### Stage 1 — `.sdf -> .mol2` Reference Conversion + Independent Converter Gate
Each unique CCD ideal `.sdf` (`<CCD>_ideal.sdf`) is converted once to `<OUT>/mol2_refs/<CCD>_ideal.mol2` via:
```bash
/home/mushakibbb/miniconda3/envs/dock2md/bin/obabel <CCD>_ideal.sdf -O <CCD>_ideal.mol2
```
**Before Dock2MD sees any `.mol2` reference**, an independent gate checks whether Open Babel preserved the declared chemical graph and 3D stereochemistry of the CCD ideal `.sdf`:
1. `.mol2` exists, is non-empty, and `obabel` exited `0`.
2. `Chem.MolFromMol2File(mol2, removeHs=False, sanitize=False)` parses non-`None` with heavy-atom count equal to `Chem.RemoveAllHs(read_ccd_ideal(sdf))`.
3. Direct Open Babel standard InChI comparison (`obabel <mol2> -oinchi` vs `obabel <sdf> -oinchi`, compared via `stereo_routes.compare_inchi`) yields verdict `"same"` (identical `/c`, `/h`, `/b`, `/t`, `/m` layers; also checked is `Chem.MolFromMol2File(..., sanitize=True)` recorded descriptively).
4. Heavy-atom 3D stereo placement (`stereo_routes.evaluate(sdf_ref, RemoveAllHs(mol2_raw), obabel)`) matches `sdf_ref` evaluated against `RemoveAllHs(raw_sdf)` on both `R1_rdkit` and `R3_openbabel` verdicts, with neither returning `stereo_differs`, `not_assessable`, or `route_error`.

Entries failing any of (1)–(4) are marked `converter_valid = False` (**converter exclusions**) and reported with exact cause; they are still executed through `dock2md build` so all `138` runs are recorded with zero silent drops, while primary parity and genuine-conflict refusal rates are reported for **both** the `converter_valid` cohort and the full `138`-entry cohort.

### Stage 2 — Gated Complex Build (`dock2md build` with `.mol2` Reference)
For each of the `138` entries, `run_mol2_check.py --out-dir <ROOT>/n1_mol2/mol2` runs the exact same CLI invocation as `run_gated_builds.py`, substituting `-l <ROOT>/n1_mol2/mol2/mol2_refs/<CCD>_ideal.mol2`:
```bash
python -m dock2md build -r <PDB>_protein.pdb -d <SID>_ligand.sdf -l <CCD>_ideal.mol2 \
    --engine generic --mode md --include-hetatm --overwrite -o <ROOT>/n1_mol2/mol2/mol2_gated/<SID>/build
```
Record `returncode`, outcome class (`completed`, `completed_no_output`, `refused_typed`, `crashed`, `timed_out`, `unclassified`), `DOCK2MD_OUTCOME` exception class, stderr tail, and wall time.

### Stage 3 — Independent 3-Route Stereo Audit on Completed `.mol2` Complex PDBs
Run `validation/independent_stereo_check/run_t4.py --out-dir <ROOT>/n1_mol2/t4_mol2_routes --gated-dir <ROOT>/n1_mol2/mol2/mol2_gated` (`run_mol2_check.py` writes `mol2_gated/gated_builds.json` with the expected schema) to verify every completed `.mol2`-built `complex.pdb` (`LIG` residue) against the authoritative `<CCD>_ideal.sdf` across `R1_rdkit`, `R2_posebusters` (`0.6.5`), and `R3_openbabel` (`3.1.0`).

---

## 4. Pre-Specified Endpoints & Decision Rules

1. **Zero Crashes (Primary Safety):** `0/138` runs classified `crashed` (`DOCK2MD_OUTCOME: unexpected_error` or unhandled traceback) under `.mol2` reference input.
2. **Genuine Stereoisomer Conflict Catch Rate (Primary Efficacy):** Among `converter_valid` entries in the `12` genuine registry conflicts (`REG_GENUINE_CLASSES`), **`100%` refused with a typed stereochemical exception** (`ChiralInversionError` or `StereochemicalAmbiguityError`, with `0` silent wrong-isomer completions). Report exact numerator/denominator and Clopper-Pearson 95% CI, plus the unexcluded `12/12` table.
3. **Full `.sdf` vs `.mol2` Parity (`3×3` / Outcome Matrix):** Cross-tabulate `.sdf` vs `.mol2` outcomes (`completed`, `refused_typed`, `crashed`/other) across all `138` entries and across `converter_valid` entries, itemizing every single discrepancy (`sdf != mol2` outcome class or exception class) by system ID and root cause.
4. **Independent 3-Route Audit on Built Complexes:** Across all completed `.mol2`-built `gated_pdb` artifacts evaluated by `run_t4.py`, `0` unexplained (`other` / `no_r1_detail`) `stereo_differs` flags (`phosphorus_only` flagged separately per T4 rules).
5. **Stop-and-Report Trigger:** If any crash occurs OR if any converter-valid genuine stereoisomer conflict completes silently (`class == "completed"`), halt before downstream validation and report as a package defect.

---

## 5. Non-Claims

- Does not test arbitrary third-party `.mol2` dialects with malformed atom types or missing `@<TRIPOS>BOND` tables beyond Open Babel 3.1.0 export of wwPDB CCD ideals (`NEG-001` tests empty bond blocks separately).
- Does not measure Population C (`472` systems) under `.mol2`.
- Any divergence between `.sdf` and `.mol2` caused by Open Babel `.sdf -> .mol2` conversion loss (e.g., Tripos aromatic/formal-charge encoding) is attributed transparently between converter representation and `Dock2MD` `_parse_mol2` / `to_rdkit()`.

---

## 6. Amendments

- **Amendment 1 (2026-11-18, post-run evaluation fix):** `run_t4.py`'s `stereo_routes.read_pdb_ligand(path, resname="LIG")` looks strictly for residue name `"LIG"` (which `LigandParser._parse_sdf` sets), whereas `LigandParser._parse_mol2` preserves the `.mol2` Tripos substructure field (`UNL`, `<1>`, `A1`/`A2`, `UNK`/`ALA`/`TRP` across the `106` built PDBs, and fails `detect-ligand` on `7/7` inspected PDBs where `UNL`/`A1`/`A2` or `UNK`/`ALA` split one ligand across two residue keys or `UNK`/`UNL` exist). Consequently, the initial `t4_mol2_routes` pass hit `route_error: ValueError: no residue LIG` on `106/106` built PDBs, and `analyse_mol2_check.py` initially ignored `route_error` when counting `stereo_differs` flags. Without touching `src/` or overwriting `t4_mol2_routes/`, `analyse_mol2_check.py` is amended to (i) report `route_error`/`not_assessable`/`undetermined` counts explicitly from `t4_mol2_routes`, and (ii) run a `CONECT`-anchored 3-route evaluation (`PDBWriter` emits `CONECT` records exclusively for the reconstructed ligand per `DD-061B`) across all `106` `.mol2`-built complex PDBs, writing `analysis_v2.{json,md}` alongside the frozen original `analysis.{json,md}`.
