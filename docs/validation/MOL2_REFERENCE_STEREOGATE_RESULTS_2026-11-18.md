# MOL2 Reference Stereochemistry Gate Validation: Results (2026-11-18)

**Evidence ID:** `EV-BENCH-308`
**Protocol:** [MOL2_REFERENCE_STEREOGATE_PROTOCOL_2026-11-18.md](MOL2_REFERENCE_STEREOGATE_PROTOCOL_2026-11-18.md) (locked at commit `6cb2aa636ee06f19eec8c2c6d18453c548e43cad`; Amendment 1 recorded post-run in §6)
**Measured Source Tree:** `6cb2aa636ee06f19eec8c2c6d18453c548e43cad` (`src/` identical to `origin/main` `fb87691f415bcbb6f08c0b6706cc4ca17de4d81e` / `6d2b94f283eb90c2096c3a415abf8de9fab732ae`)
**Scripts:** [`validation/mol2_reference_check/run_mol2_check.py`](../../validation/mol2_reference_check/run_mol2_check.py), [`validation/mol2_reference_check/analyse_mol2_check.py`](../../validation/mol2_reference_check/analyse_mol2_check.py)
**Artifact Root (untracked raw runs):** `/mnt/d/Research_works/Dock2MD/Claude/release_050_validations_2026-11-18/n1_mol2/`

---

## 1. Environment & Scope

- **Environment:** `dock2md` conda env (`Python 3.12.13`, `RDKit 2026.03.6`, `posebusters 0.6.5`, `Open Babel 3.1.0 -- Nov 30 2023 -- 20:44:30`), `workers=8`, sequential stages (`108.4 s` for the 138 `.mol2` builds + converter gate).
- **Cohort:** All `138` Discrepancy Registry entries (`validation/data/manifests/validation_f_population_b_discrepancies.yaml`; `107` unique CCD ideals).

---

## 2. Executive Summary

| Metric | `.sdf` Baseline (`6d2b94f2`) | `.mol2` Reference (`6d2b94f2`) | Notes |
| --- | --- | --- | --- |
| Entries evaluated / Crashed (`unexpected_error`) | `138` / `0` | `138` / `0` | Zero unhandled crashes across all runs |
| Outcomes (`completed` / `refused_typed`) | `117` / `21` | `106` / `32` | `.sdf` matches `EV-BENCH-293` / `295` identically |
| Converter fidelity gate (before Dock2MD) | n/a | `101/107` unique CCDs (`132/138` entries) | `6` unique CCDs (`6` entries) altered or unparseable after `.sdf -> .mol2` |
| Genuine stereo conflicts (`n=12`, all converter-valid) | `12/12` stereo refusal | `9/12` stereo refusal (`75.0%`, 95% CI `0.4281–0.9451`) + `3/12` upstream `FileParsingError` | **`0/12` silent wrong-isomer completions** (`12/12` typed refusals total; pre-specified Endpoint 2 `100%` stereo-exception target is **not met** because `3/12` stopped upstream at `FileParsingError` before reaching `DD-479`) |
| Converter-valid parity (`n=132`) | — | `118/132` exact `(class, exc_class)` parity | All `14` differences are upstream `FileParsingError` refusals (#600) |
| Post-hoc RDKit-sanitizability split (`n=132`: `49` pass / `83` fail `MolFromMol2File(..., sanitize=True)`) | — | **`49/49`** sanitized vs. `69/83` non-sanitized exact parity | `14/83` non-sanitized entries hit `FileParsingError` (#600); post-hoc diagnostic split |
| Complex PDB 3-route audit (original `run_t4`, `resname="LIG"`) | `117`: `116/117` pass + `1` `phosphorus_only` (`9IH0_A1I43`) | `106/106` `route_error` | Pre-specified Endpoint 4 **not met** under `run_t4`; `_parse_mol2` retains Tripos substructure names (`UNL`, `<1>`, etc.; #599) |
| Complex PDB 3-route audit (Amendment 1 `CONECT`-anchored) | — | **`0/106` `route_error`; `105/105` converter-valid `same` (`R2`, `R3`)** | `R1_rdkit`: `10 same`, `95 mapping_dependent`, `1 phosphorus_only` (`9IH0_A1I43`) |

---

## 3. Converter Gate & Full Cohort Outcome Comparison

### 3.1 Paired Contingency Table (`SDF -> MOL2`)
- **Full `138` entries:** `completed->completed = 105`, `completed->refused_typed = 12`, `refused_typed->completed = 1` (`8R2Z_XR9`), `refused_typed->refused_typed = 20`.
- **`132` converter-valid entries:** `completed->completed = 105`, `completed->refused_typed = 9`, `refused_typed->refused_typed = 18` (`0` flipped from refused to completed).
- **`132` converter-valid `.mol2` outcome tally:** `105` `completed`, `14` `FileParsingError`, `8` `ChiralInversionError`, `4` `CoordinateTransferError`, `1` `StereochemicalAmbiguityError`.

### 3.2 Genuine Stereoisomer Conflicts (`REG_GENUINE_CLASSES`, `n = 12`)

Every genuine stereoisomer conflict passed the independent converter gate (`12/12` `converter_valid = True`), and **`0/12` completed silently under `.mol2`**:

| System | DD-242 Class | `.sdf` Outcome | `.mol2` Outcome | Root Cause if Differing |
| --- | --- | --- | --- | --- |
| `7FC7_COA` | `refused_inversion_DD242` | `ChiralInversionError` | `ChiralInversionError` | Parity (`DD-479`) |
| `8BRN_R9X` | `refused_inversion_DD242` | `ChiralInversionError` | `ChiralInversionError` | Parity (`DD-479`) |
| `8KGB_GST` | `refused_ez_flip_DD242` | `ChiralInversionError` | `ChiralInversionError` | Parity (`DD-479` E/Z check) |
| `8WDQ_IPD` | `refused_inversion_DD242` | `ChiralInversionError` | `ChiralInversionError` | Parity (`DD-479`) |
| `8YP5_1FM` | `refused_ambiguous` | `StereochemicalAmbiguityError` | `StereochemicalAmbiguityError` | Parity (`DD-479`) |
| `9G97_LOP` | `refused_ez_flip_DD242` | `ChiralInversionError` | `ChiralInversionError` | Parity (`DD-479` E/Z check) |
| `9R08_FPS` | `refused_ez_flip_DD242` | `ChiralInversionError` | `ChiralInversionError` | Parity (`DD-479` E/Z check) |
| `8RNN_PDN` | `refused_ez_flip_DD242` | `ChiralInversionError` | `ChiralInversionError` | Parity (`DD-479` E/Z check) |
| `8T5W_E4Z` | `refused_inversion_DD242` | `ChiralInversionError` | `ChiralInversionError` | Parity (`DD-479`) |
| `9IXR_CTJ` | `refused_inversion_DD242` | `ChiralInversionError` | `FileParsingError` | Upstream `Can't kekulize` on Tripos `ar` in `.mol2` (#600) |
| `8JZG_SAM` | `refused_inversion_DD242` | `ChiralInversionError` | `FileParsingError` | Upstream sulfonium/aromatic `non-ring atom marked aromatic` (#600) |
| `8VCW_SAM` | `refused_inversion_DD242` | `ChiralInversionError` | `FileParsingError` | Same as `8JZG_SAM` (#600) |

---

## 4. Root-Cause Diagnosis of `.sdf` vs. `.mol2` Differences (`20` Entries Total)

1. **`14` converter-valid `FileParsingError` refusals (GitHub issue `#600`):** On `7U9D_M2R`, `8A45_HTL`, `8BEO_TDK`, `8DHU_91P`, `8DIO_91P`, `8G2L_NAJ`, `8H53_4AD`, `8SWQ_DIH`, `8V9I_A1AAN`, `9I2U_SFC`, `9IL7_A1L2O`, `9IXR_CTJ`, `8JZG_SAM`, and `8VCW_SAM`, Open Babel's `.sdf -> .mol2` conversion preserved the exact heavy-atom graph and standard InChI, yet `Chem.MolFromMol2File(..., sanitize=True)` returned `None` (`rdkit_mol2_sanitized_ok=False`) and `LigandParser._parse_mol2` + `RDKitTopologyExtractor.to_rdkit()` refused cleanly with `FileParsingError` (`RDKit failed to sanitize ligand topology`: explicit valence `N, 4` without formal charge, or `Can't kekulize` / `non-ring atom marked aromatic`). Unlike `.sdf` (`_parse_sdf`), `_parse_mol2` (`src/dock2md/parser.py:997,1004`) sets `charge=0.0` and `formal_charge=0` on all atoms — an observed parser difference consistent with sanitization refusal on these `14` entries, though not established as sole cause by a patched-source run (`src/` unchanged). In a **post-hoc** split by external RDKit `.mol2` sanitizability (`n=132`), all `49` entries with `rdkit_mol2_sanitized_ok=True` showed `49/49` exact `(class, exc_class)` agreement with `.sdf`, while among the `83` entries with `rdkit_mol2_sanitized_ok=False`, **`69/83` still achieved exact parity** with `.sdf` and `14/83` refused via `FileParsingError` (so `rdkit_mol2_sanitized_ok=False` does not itself predict failure).
2. **`6` converter-excluded entries (Open Babel `.sdf -> .mol2` representation loss):**
   - `4` entries (`8GB1_YWI` Br->`Du`, `8IXV_RZO` Cl->`Du`, `9HJG_A1IVH` Cl->`Du`, `7WG0_MNH` Mn->`Du`): Open Babel emitted Tripos dummy element `Du`, which Dock2MD refused cleanly with `MissingHeavyAtomError`.
   - `8R30_XR3`: unparseable by both RDKit `MolFromMol2File` and `LigandParser._parse_mol2` (`FileParsingError`, where `.sdf` refused at H-placement `CoordinateTransferError`).
   - `8R2Z_XR9`: Open Babel dropped a boron-bound hydrogen (`InChI=1S/C8H7BNO2... -> C8H6BNO2...`), altering molecular formula (`direct_inchi = not_assessable`); Dock2MD refused the unchanged `.sdf` at `DD-375` H-placement (`CoordinateTransferError`: `H14 is 1.22 A from C8`) but completed the `.mol2` copy because the misplaced H was no longer present.

---

## 5. Independent 3-Route Verification of `.mol2`-Built Complex PDBs (`n = 106`)

- **Original `run_t4` finding (`route_error = 106/106`) & GitHub issue `#599`:** `run_t4.py` searches for `resname="LIG"` in `complex.pdb` (set by `_parse_sdf`). Because `_parse_mol2` retains raw Tripos substructure names (`UNL`, `<1>`, `A1`/`A2`, `UNK`, `ALA`, `TRP`), `t4_mol2_routes` raised `ValueError: no residue LIG` on all `106/106` built PDBs, and **`5/106` built PDBs** (`7YKV_IXK`, `8QPL_F42`, `8V2K_PLI`, `9FPP_F42`, `9KN2_RDF`) split one ligand across two PDB residue keys on chain `L` (causing subsequent `detect-ligand` to refuse on `7/7` inspected PDBs).
- **Amendment 1 `CONECT`-anchored 3-route check (`0/106` `route_error`):** Evaluating the reconstructed ligand extracted via `DD-061B` `CONECT` records against `<CCD>_ideal.sdf`:
  - **`105/105` converter-valid built complexes** returned **`same`** on both `R2_posebusters` (`0.6.5`) and `R3_openbabel` (`3.1.0`), with `R1_rdkit` across `105` converter-valid complexes giving `9` `same`, `95` `mapping_dependent`, and `1` `phosphorus_only` (`9IH0_A1I43`, matching `.sdf` `t4` identically; across all `106`: `10 same`, `95 mapping_dependent`, `1 phosphorus_only`). Unexplained converter-valid flags: **`0/105`**.
  - On converter-invalid `8R2Z_XR9` (formula missing one H in `.mol2`), `R2` returned `not_assessable` and `R3` returned `undetermined` (`R1`: `same`).

---

## 6. What This Supports & Limits

- **Supports:** Replaces Limitation `L48`'s unit-test-only status for the `DD-479` stereo gate with real cohort evidence across `138` discrepancy-registry systems (`0/138` crashes, `0/12` silent stereoisomer completions, `9/12` explicit `DD-479` stereo-gate refusals + `3/12` upstream `FileParsingError` refusals [Endpoint 2 `100%` stereo-exception class not met], post-hoc `49/49` RDKit-sanitizable parity and `69/83` non-sanitizable parity, and `105/105` Amendment-1 `CONECT`-anchored PoseBusters/OpenBabel agreement on converter-valid builds [unamended Endpoint 4 `run_t4` hit `106/106` `route_error`]). Surfaces two post-`v0.5.0` `.mol2` parser scope boundaries filed as issues `#599` (Tripos substructure names/residue splitting) and `#600` (`charge=0.0` / sanitization failures on `N+`/`S+`/aromatic `.mol2`), which remain part of the updated `L48` scope boundary.
- **Limits:** Tested on Open Babel 3.1.0 `.mol2` exports of wwPDB CCD ideals, not arbitrary external `.mol2` writers (which can lose even more information if bond tables are missing, cf. `NEG-001`); does not measure Population C under `.mol2`.
