# Dock2MD Internal Evidence Ledger

**Status:** internal technical evidence document, not manuscript prose.
**Purpose:** preserve empirical, architectural, regression, benchmark,
and scientific observations accumulated during development, in a form
that can later support manuscript Methods/Results, Supplementary
Methods, software-validation reporting, GitHub technical
documentation, and future design decisions.

**Compiled:** 2026-07-06, against commit `5e22dd2` plus the currently
uncommitted provenance checkpoint (working tree at ledger-creation
time). Every exact number below was traced to a specific test,
source location, or freshly-reproduced command output during this
checkpoint -- not taken from unverified recollection.

**Bookkeeping refresh (2026-07-11, commit `9a63572`):** the individual
entries above retain their original `5e22dd2`-compiled evidentiary
basis and were not re-verified in this pass. Only the ID-count/
readiness-classification bookkeeping (then §24, now §25 after the
2026-07-19 refresh below) was recomputed against current HEAD, by
direct count, during a documentation-hygiene checkpoint -- see the
updated staleness note and arithmetic check there for the real
current total.

**Bookkeeping refresh (2026-07-19, MD subsystem + ranking-redesign
backfill):** a project-owner-directed consistency audit found the
ledger had zero EV-entries for the entire MD subsystem (DD-063
through DD-077) despite that arc having shipped, tested, and
real-verified across ten checkpoints -- a genuine documentation-debt
gap, not a design or implementation issue. Closed by adding §24 (MD
Subsystem Evidence, `EV-MD-001`–`018`, covering DD-063A-E/064A-D/065
through 073/075-077) and extending §23 (`EV-RANK-008`–`011`, covering
DD-074A-D, the ranking-configuration redesign -- thematically part of
the ranking layer, not MD). The same audit found and corrected two
real, pre-existing internal-consistency defects, unrelated to the new
content: §23's own header claimed "PLANNED / NOT IMPLEMENTED" for the
master workflow YAML/ranking layer, contradicted by that same
section's own EV-RANK-006/007 entries documenting its real
implementation; and EV-ARCH-001's rationale clause ("no molecular
dynamics simulation runs anywhere in Dock2MD") was directly
contradicted by the very MD subsystem this refresh documents -- both
corrected in place per this document's own closing policy (corrected,
not deleted). `docs/DESIGN_DECISIONS.md`'s DD-047 status tag (stale
"[PLANNED / NOT IMPLEMENTED]" despite its own text documenting a
completed, evidence-backed implementation) was also found and
corrected in the same pass, though that fix lives in
`DESIGN_DECISIONS.md` itself, not here. See §25's updated staleness
note and arithmetic check for the current total; the pre-existing
62-ID unclassified backlog (`EV-PREP-*`/`EV-RUN-*`/`EV-BOX-*`/
`EV-RANK-001`–`007`/`EV-ADAPT-012`–`021`/`EV-LIMIT-032`–`047`) was
explicitly out of scope for this pass and remains unclassified.

**Bookkeeping refresh (2026-07-19, later the same day -- DD-081):**
`OpenFFBackend`, the third real `ParameterizationBackend` conformer
(SMIRNOFF/OpenFF), was implemented and real-verified end to end in the
same session. Added `EV-MD-019` to §24, and updated `EV-MD-004`'s own
readiness-bucket note (it had said "no `OpenFFBackend` implementation
was ever shipped," now false) to point readers to `EV-MD-019` rather
than leaving a newly-stale claim in place. §25's readiness
classification and total-ID-count arithmetic updated to match (182
classified, 244 total unique IDs).

## Evidence classification legend

| Class | Meaning |
|---|---|
| **VERIFIED EMPIRICALLY** | Reproduced by actually running code/tests during this checkpoint (or an existing, currently-passing committed test asserts it). |
| **VERIFIED BY SOURCE INSPECTION** | Confirmed by reading the actual implementation; not itself a runtime measurement, but the code unambiguously does what's claimed. |
| **SYNTHETIC TEST** | A real, passing test, but over hand-constructed/synthetic data rather than a real docking/PLIP result. |
| **REGRESSION BASELINE** | An exact value a committed test pins as the expected result; a future change that breaks it is a regression, not necessarily a bug. |
| **ARCHITECTURAL DECISION** | A deliberate design choice, documented in code/comments, not itself an empirical measurement. |
| **KNOWN LIMITATION** | An acknowledged gap or constraint, not a defect being silently ignored. |
| **PRELIMINARY OBSERVATION** | A real result, but from a small sample, non-committed fixtures, or otherwise insufficient for a general claim. |
| **historical observation — not independently reproduced in this checkpoint** | A claim that could not be traced to a committed, reproducible source during this audit; not upgraded to verified status. |

---

## 1. Reconstruction Evidence (EV-REC-*)

### EV-REC-001 — CID 3152 exact reconstruction MD5 baseline
- **Category:** REC
- **Claim:** Standalone `build` reconstruction of CID 3152 pose 1 (MD mode) produces a PDB file with MD5 `06d664fda4e5bff6f460f9278430237e`.
- **Evidence class:** VERIFIED EMPIRICALLY + REGRESSION BASELINE
- **Fixture:** `tests/fixtures/cid3152/{receptor.pdbqt, cid3152_docking.pdbqt, cid3152_ligand.sdf}`
- **Test:** `tests/regression/test_reconstruction_regression.py::test_standalone_build_output_md5`
- **Exact result:** `06d664fda4e5bff6f460f9278430237e`; reconstructed complex has 4997 protein atoms, 57 ligand atoms (28 heavy + 29 hydrogen).
- **Configuration:** `BuildMode.MD`; reference ligand = `cid3152_ligand.sdf` (explicit file); `validate=True` (default).
- **Interpretation:** MD5 equality proves the reconstruction pipeline (parsing, atom mapping, coordinate transfer, hydrogen placement, PDB serialization) produces byte-identical output to a previously-accepted baseline, across whatever code changes occurred between the baseline's creation and this check.
- **What it does NOT prove:** it does not prove the reconstruction is scientifically correct in any absolute sense (e.g., that the hydrogen placement is the true lowest-energy conformation, or that the mapped pose is the "right" answer to reconstruct) -- only that today's output matches a specific, previously-accepted reference byte-for-byte. It also says nothing about any other compound, pose, or receptor.
- **Limitations:** single compound, single pose, single receptor.
- **Potential manuscript use:** Results/software-validation -- "exact reconstruction reproducibility."

### EV-REC-002 — Atom mapping and heavy-atom count
- **Category:** REC
- **Claim:** CID 3152's reference ligand has 28 heavy atoms, all successfully name-mapped onto the docking pose.
- **Evidence class:** VERIFIED EMPIRICALLY
- **Test:** `test_reconstruction_regression.py::test_established_protein_and_ligand_atom_counts`, `test_all_28_heavy_atoms_mapped_no_missing_atom_error`
- **Exact result:** protein 4997 atoms; ligand 57 atoms total, 28 heavy; live `build` run logs "Mapped 28 heavy atoms by name."
- **Interpretation:** confirms `AtomMapper`'s name-based matching succeeded for every heavy atom of this specific ligand/pose pair, with no fallback to positional or graph-based matching needed.
- **Potential manuscript use:** Methods -- atom-mapping strategy description.

### EV-REC-003 — Ligand-RMSD regression against an established expected complex
- **Category:** REC
- **Claim:** A freshly reconstructed CID 3152 complex has heavy-atom ligand RMSD < 0.1 Å against `tests/fixtures/cid3152/expected_complex.pdb`.
- **Evidence class:** VERIFIED EMPIRICALLY + REGRESSION BASELINE
- **Test:** `test_reconstruction_regression.py::test_reconstructed_ligand_rmsd_within_tolerance`
- **Interpretation:** an independent, geometry-based (not byte-exact) corroboration of EV-REC-001, exercising the same `compare`/`LigandComparator` code path a user would use directly.

### EV-REC-004 — Bond-order preservation check
- **Category:** REC
- **Claim:** MD-mode reconstruction's ligand topology is verified identical to the original reference ligand's topology (only coordinates change).
- **Evidence class:** VERIFIED BY SOURCE INSPECTION (`BondOrderPreserver.verify`, invoked in `engine.py::_reconstruct_md` when `validate=True`) + VERIFIED EMPIRICALLY (passes for CID 3152 on every reconstruction test run).
- **Limitations:** guards against a regression in Dock2MD's own transfer code; does not independently validate the reference ligand's chemistry itself.

---

## 2. Visualization / Heavy-Atom Reconstruction Evidence (EV-REC-1xx)

**Framing:** visualization (heavy-atom) reconstruction is documented here as a distinct, non-equivalent code path -- not as a chemically equivalent alternative to reference-chemistry reconstruction.

### EV-REC-101 — Heavy-atom-only content, no fabricated chemistry
- **Category:** REC / ARCH
- **Claim:** Visualization-mode reconstruction of CID 3152 produces exactly 28 atoms (all heavy, zero hydrogens), `bonds == []`, `rdkit_mol is None`.
- **Evidence class:** VERIFIED EMPIRICALLY
- **Test:** `test_reconstruction_regression.py::test_visualization_mode_preserves_geometry_and_stays_heavy_atom_only`
- **Interpretation:** confirms visualization mode never silently fabricates bonds, hydrogens, or an RDKit molecule -- it stays exactly what it claims to be.

### EV-REC-102 — Coordinate RMSD before/after residue-metadata normalization
- **Category:** REC / ARCH
- **Claim:** Normalizing visualization-mode ligand residue metadata (`residue_name`/`residue_index`/`chain_id` -> `LIG`/`1`/`L`) changes no coordinate.
- **Evidence class:** VERIFIED EMPIRICALLY
- **Exact result:** RMSD = `0.0000000000` Å (asserted via `pytest.approx(0.0, abs=1e-9)` against a fresh `DockingPoseParser` re-parse), same test as EV-REC-101.
- **Interpretation:** the metadata fix is provably metadata-only; it cannot be the source of any chemistry-affecting difference between MD and visualization reconstruction.

### EV-REC-103 — Validation result after the residue-metadata fix
- **Category:** REC / KNOWN LIMITATION (pre-fix) resolved
- **Claim:** Before the fix, visualization-mode reconstruction of `cid3152_docking.pdbqt` failed `ComplexValidator` with 28 "Invalid residue number" errors (one per ligand heavy atom, all carrying `residue_index=0` from this specific docking file's own PDBQT convention). After the fix, the same reconstruction succeeds with validation fully enabled.
- **Evidence class:** VERIFIED EMPIRICALLY
- **Test:** `test_reconstruction_regression.py::test_visualization_mode_succeeds_with_validation_enabled`, `test_visualization_mode_normalizes_ligand_residue_metadata`
- **Root cause (verified by source inspection):** `ComplexValidator` rejects `atom.residue_index < 1` (`src/dock2md/validator.py:55`); `cid3152_docking.pdbqt`'s raw ligand HETATM lines carry `residue_index=0`, a convention that varies by which tool produced the PDBQT (three other locally-available real docking files carried `residue_index=1` and never triggered this).
- **Limitations:** the "varies by producing tool" claim is corroborated by only 2 distinct conventions observed across 4 real files (see EV-REC-104); not a survey of PDBQT-writing tools in general.

### EV-REC-104 — Cross-tool PDBQT residue-index convention comparison
- **Category:** REC / PRELIMINARY OBSERVATION
- **Claim:** `cid3152_docking.pdbqt`'s ligand HETATM lines use `residue_index=0`; three other real, locally-available docking files (`receptor_clean/{907529,1771653,442317}_*_out.pdbqt`) use `residue_index=1`.
- **Evidence class:** VERIFIED EMPIRICALLY, but **historical observation — not independently reproduced from committed repository fixtures** for the three `receptor_clean/*` files specifically: these files are present on the local development disk but are explicitly excluded from git tracking (`.gitignore` lines 44-46: `/receptor_clean.pdbqt`, `/receptor_clean/`, `/receptor_clean_ligands/`). A fresh clone of the repository would not have them. The `cid3152_docking.pdbqt` half of this claim (the committed fixture) is fully reproducible from the repository.
- **Potential manuscript use:** Supplementary Methods, with the above caveat stated explicitly if used at all.

---

## 3. PLIP Evidence (EV-PLIP-*)

### EV-PLIP-001 — CID 3152 normalized interaction row baseline
- **Category:** PLIP
- **Claim:** 12 normalized interaction rows: 1 hydrogen_bond, 9 hydrophobic, 2 pi_stacking.
- **Evidence class:** VERIFIED EMPIRICALLY + REGRESSION BASELINE
- **Test:** `tests/regression/test_plip_regression.py::test_cid3152_normalized_interaction_rows_exact_breakdown`
- **Configuration:** MD mode, explicit ligand, real PLIP (never mocked).
- **Potential manuscript use:** Results/software-validation -- exact PLIP regression.

### EV-PLIP-002 — Raw-row-to-feature collapse examples (CID 3152)
- **Category:** PLIP / FP
- **Claim:** Several residues receive multiple raw PLIP contact rows that collapse to one canonical fingerprint feature; residues with two different interaction *types* keep both as distinct features.
- **Evidence class:** VERIFIED EMPIRICALLY (freshly regenerated this checkpoint via a live `dock2md interactions` run)
- **Exact result:**
  - `TYR341`: 4 hydrophobic rows (protein/ligand atom-id pairs 3076↔5004, 3078↔5006, 3073↔5013, 3075↔5012) → 1 feature (`A:TYR341:hydrophobic`).
  - `PHE338`: 2 hydrophobic rows (3047↔5004, 3049↔5007) → 1 feature (`A:PHE338:hydrophobic`).
  - `TRP286`: 1 hydrophobic row (2574↔5010) + 1 pi_stacking row (ring atoms) → 2 distinct features (`A:TRP286:hydrophobic`, `A:TRP286:pi_stacking`).
  - `TRP86`: 1 hydrophobic row (768↔5017) + 1 pi_stacking row → 2 distinct features (`A:TRP86:hydrophobic`, `A:TRP86:pi_stacking`).
- **Interpretation:** demonstrates the fingerprint's residue+type-level dedup concretely, on real data, not just in the abstract.
- **Potential manuscript use:** Methods -- fingerprint construction; Results -- concrete worked example.

### EV-PLIP-003 — Established 8-feature CID 3152 fingerprint
- **Category:** PLIP / FP
- **Claim:** `A:PHE295:hydrogen_bond`, `A:PHE338:hydrophobic`, `A:TRP286:hydrophobic`, `A:TRP286:pi_stacking`, `A:TRP86:hydrophobic`, `A:TRP86:pi_stacking`, `A:TYR337:hydrophobic`, `A:TYR341:hydrophobic` (8 features).
- **Evidence class:** VERIFIED EMPIRICALLY + REGRESSION BASELINE
- **Test:** `test_plip_regression.py::test_cid3152_canonical_fingerprint_exact_eight_features`

### EV-PLIP-004 — Open Babel/PLIP chemistry-inference behavior (source-level)
- **Category:** PLIP / ARCH
- **Claim:** PLIP's `load_pdb()` reads the temporary complex PDB via Open Babel's own geometry-based bond perception (no `CONECT` records are ever written by Dock2MD's serializer, confirmed by direct byte-count in both MD and visualization output), and unconditionally calls `OBMol.AddPolarHydrogens()`.
- **Evidence class:** VERIFIED BY SOURCE INSPECTION (`plip/structure/preparation.py:1563`, `plip/basic/supplemental.py:414-434` in the installed PLIP 3.0.0 package; `src/dock2md/plip_runner.py::serialize_complex_for_plip`) + VERIFIED EMPIRICALLY (direct `pybel`/`OBMol` inspection of the serialized PDB: 0 `CONECT` records in both modes; identical 24 perceived aromatic bonds for CID 3152's 2 rings in both MD and visualization mode).
- **Interpretation:** PLIP does not require Dock2MD's own bond-order/aromaticity/charge information to function -- it re-derives all of it from geometry, regardless of reconstruction mode. Explicit hydrogens (present in MD mode, absent in visualization mode until PLIP's own `AddPolarHydrogens()` runs) are the one piece of chemistry information that genuinely differs between modes at the point PLIP receives it.
- **Potential manuscript use:** Methods -- PLIP integration/normalization; Discussion -- why chemistry basis matters for some interaction categories and not others.

### EV-PLIP-005 — Charged-group detection is heavy-atom-connectivity-based, not explicit-hydrogen-based
- **Category:** PLIP / ARCH
- **Claim:** PLIP's `is_functional_group()` (salt-bridge/pi-cation charged-group detection) pattern-matches heavy-atom element + neighbor count + hybridization (e.g., a tertiary amine is flagged positively-chargeable because it is "sp3 N with ≥3 heavy neighbors"), never checking `GetFormalCharge()` or explicit hydrogen count directly.
- **Evidence class:** VERIFIED BY SOURCE INSPECTION (`plip/structure/preparation.py:745-787` for `is_functional_group` itself; `append_if_charged_func_group`, which calls it, starts at line 659)
- **Interpretation:** this is the mechanistic reason salt-bridge/pi-cation detection showed no divergence between MD and visualization mode in the compounds tested (EV-PLIP-101), while hydrogen-bond detection did in one case.

### EV-PLIP-101 — Four-compound MD-vs-heavy-atom PLIP comparison
- **Category:** PLIP / PRELIMINARY OBSERVATION
- **Claim:** Across 4 real compounds, comparing MD reconstruction against heavy-atom (visualization) reconstruction fed directly to PLIP (via the lower-level `BuildEngine.reconstruct` → `serialize_complex_for_plip` → `PLIPRunner.analyze` → `normalize_interactions` chain, bypassing the now-MD-only `InteractionsConfig`):

| CID | MD rows | Fast rows | Jaccard | MD-only feature | Fast-only feature |
|---|---|---|---|---|---|
| 3152 | 12 (1 HB / 9 hydrophobic / 2 π-stack) | 12 (identical) | 1.0000 | none | none |
| 907529 | 12 (8 HB / 2 hydrophobic / 2 salt-bridge) | 12 (identical) | 1.0000 | none | none |
| 1771653 | 9 (8 hydrophobic / 1 salt-bridge) | 9 (identical) | 1.0000 | none | none |
| 442317 | 9 (2 HB / 5 hydrophobic / 2 π-stack) | 9 (identical counts) | **0.8750** | `A:ALA59:hydrogen_bond` | none |
- **Evidence class:** VERIFIED EMPIRICALLY (freshly re-run in full during this checkpoint, using the real, normalized `InteractionRecord`/`InteractionFingerprint` objects, not raw counts alone) for the *mechanism and the CID 3152 result specifically* (committed fixture). **historical observation — not independently reproduced from committed repository fixtures** for the 907529/1771653/442317 rows specifically: their receptor/docking/ligand files live at `receptor_clean.pdbqt`, `receptor_clean/*_out.pdbqt`, `receptor_clean_ligands/Conformer3D_COMPOUND_CID_*.sdf`, all explicitly gitignored (see EV-REC-104) -- a fresh clone of this repository cannot reproduce these three rows.
- **Divergence detail (CID 442317):** MD mode found a hydrogen bond to `ALA59` (ligand as acceptor) that visualization mode did not; visualization mode instead found a second hydrogen bond to `THR63` (a different donor/acceptor role than its first `THR63` contact) that MD mode did not report as a *second* distinct residue-level feature. Net effect at the fingerprint level: one MD-only feature lost, zero fast-only features fabricated. `ALA59`'s *residue* remained engaged in both (via a separately-detected hydrophobic contact), so residue-level retention was unaffected even though exact-feature retention was not.
- **Sample basis:** based on normalized interaction *rows* (`InteractionRecord` objects with full chain/resname/resnum/type/distance/angle), not merely row counts -- the comparison used `(interaction_type, protein_chain, protein_resname, protein_resnum, distance, angle)` as the row-level comparison key.
- **Limitations:** N=4 real compounds is a small sample; 0 of the 4 exercised pi-cation, halogen-bond, water-bridge, or metal-complex categories at all. **This must not be described as a validated benchmark of MD-vs-heavy-atom equivalence.**
- **Potential manuscript use:** Discussion -- "requires broader benchmark/validation before manuscript use" (see §17).

### EV-PLIP-102 — DHODH top-20% library-scale interaction-fingerprint run (`docs/DHODH_TOP20_BENCHMARK.md`)
- **Category:** PLIP / PRELIMINARY OBSERVATION
- **Claim:** A real, mid-large-library (~1,735-compound, 1,557 identity-matched) docking run against human DHODH, restricted via Dock2MD's own `--scores-input`/`--top-percent 20`/`--selection-unit compound` mechanism to the top-20% by score (312 compounds, `ceil(1557 × 0.20) = 312`, confirmed against `score_selection.py`'s real semantics), run end to end through reconstruction, PLIP, and fingerprint generation. 294/312 (94.2%) succeeded; 18 failed with `MissingHeavyAtomError`, root-caused to a real PDBQT atom-type column-parsing bug (a negative partial-charge field shifting a fixed-width element-symbol column, silently turning `Cl` into `C`). Descriptive only -- no required-feature policy was active, so this characterizes the observed PLIP interaction distribution in this pocket for this library, not a screening outcome or biological claim.
- **Evidence class:** VERIFIED EMPIRICALLY (a real run, real measured numbers) for what happened in this specific historical run -- **not independently reproducible from this repository's own contents**: the raw run artifacts (`experiments/dhodh_top20/`) were never committed and no longer exist in this checkout; this document is the only surviving record.
- **Real, load-bearing consequence found by this run:** the PDBQT column-parsing bug it discovered was fixed in the same commit that introduced this report (`588e740`) -- `_extract_pdbqt_atom_type()` (`parser.py`), applied uniformly across `ProteinParser`/`LigandParser`/`DockingPoseParser`, with a dedicated regression test (`tests/unit/test_pdbqt_atom_type_parsing.py`) that explicitly cites this benchmark as the bug's real-world origin. Confirmed by direct source inspection (2026-07-20): the fix is real and current. The benchmark's own reported 5.8% exclusion rate is therefore a historical fact about this specific run, not a current expectation -- a rerun today would likely recover most or all of the 18 excluded compounds, though this was not independently re-tested.
- **Limitations:** single-pose (best-scoring pose per compound), single run, no replicates, no statistical significance testing -- explicitly, by the document's own text, not a claim of biological validation, inhibitory activity, or binding affinity. Sub-stage timing (identity resolution vs. reconstruction vs. PLIP) is not separately measurable without source instrumentation. **This must not be described as a validated screening benchmark.**
- **Potential manuscript use:** Discussion/Supplementary -- "requires broader benchmark/validation before manuscript use," and a real example of a library-scale run surfacing a genuine parser defect that a small-fixture test suite had not (the same real-bug-found-by-scale pattern this project's own MD checkpoints (DD-081/082/083) independently exhibited).

---

## 4. PubChem Evidence (EV-PUBCHEM-*)

### EV-PUBCHEM-001 — Official PUG REST endpoint pattern and 3D-first/2D-fallback policy
- **Category:** PUBCHEM / ARCH
- **Claim:** Dock2MD retrieves reference ligands from `https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/cid/<cid>/SDF?record_type=<3d|2d>`, attempting `record_type=3d` first and falling back to `record_type=2d` only on an HTTP failure for the 3D request.
- **Evidence class:** VERIFIED BY SOURCE INSPECTION (`src/dock2md/pubchem_client.py:56, 216-239`)

### EV-PUBCHEM-002 — CID/SDF validation logic
- **Category:** PUBCHEM
- **Claim:** `fetch_validated_sdf` rejects an empty response, a non-SDF response, and an SDF whose embedded `PUBCHEM_COMPOUND_CID` tag disagrees with the requested CID.
- **Evidence class:** VERIFIED EMPIRICALLY (offline, mocked network)
- **Test:** `tests/unit/test_pubchem_offline.py::test_fetch_validated_sdf_rejects_empty_response`, `..._rejects_non_sdf_response`, `..._rejects_cid_tag_mismatch`

### EV-PUBCHEM-003 — Explicit-CID marker extraction policy
- **Category:** PUBCHEM
- **Claim:** `extract_explicit_cid` recognizes `CID_1234`, `COMPOUND_CID_1234`, `PUBCHEM_CID_1234`, `PUBCHEM_1234`, and the glued form `CID1234`; a bare numeric filename (`1771653_uff_E=355.78_out.pdbqt`) and a filename merely containing the substring "acid" are both correctly *not* matched.
- **Evidence class:** VERIFIED EMPIRICALLY
- **Test:** `test_pubchem_offline.py::test_extract_explicit_cid` (7 parametrized cases)

### EV-PUBCHEM-004 — Per-run cache with positive and negative caching
- **Category:** PUBCHEM
- **Claim:** A CID resolved twice in one run hits the network at most once (positive caching); a previously-failed CID is not retried within the same run (negative caching); a later success clears a prior cached failure.
- **Evidence class:** VERIFIED EMPIRICALLY
- **Test:** `test_pubchem_offline.py::test_resolve_pubchem_sdf_caches_across_calls`, `..._does_not_retry_cached_failure`, `test_cache_success_clears_prior_failure`
- **Limitation:** cache is explicitly per-run/in-memory only (`PubChemLigandCache`) -- no persistence across separate invocations (see EV-LIMIT table).

### EV-PUBCHEM-005 — `--identifier-source pubchem` numeric-only policy
- **Category:** PUBCHEM
- **Claim:** `resolve_identifier_as_cid` accepts a purely numeric identifier (`"1771653"` → `1771653`) and rejects non-numeric identifiers (`"CHEMBL20456"`, `"aspirin"` → `None`).
- **Evidence class:** VERIFIED EMPIRICALLY
- **Test:** `test_pubchem_offline.py::test_resolve_identifier_as_cid_numeric`, `..._non_numeric_is_none`

### EV-PUBCHEM-006 — Live PubChem retrieval, CID 3152 (one-time check)
- **Category:** PUBCHEM
- **Claim:** A real, live network request to PubChem's PUG REST 3D-SDF endpoint for CID 3152 succeeded, once, at the time this ledger was compiled.
- **Evidence class:** **VERIFIED EMPIRICALLY -- LIVE EXTERNAL-SERVICE CHECK, single occurrence, external-service evidence only.** This is **not** a regression baseline: it is not repeated by the test suite, is not enforced on every run, and cannot be, since it depends on a third-party service outside Dock2MD's control.
- **Exact result (that date only):** succeeded in 958.4 ms, returned an 8771-byte SDF whose first line is `3152` (the CID itself, as PubChem's SDF format convention places it).
- **What this supports:** live integration feasibility -- i.e., that Dock2MD's PubChem client, endpoint construction, and SDF-validation logic worked correctly against the real, live service as of the check date.
- **What this must NOT be read to imply:** permanent PubChem availability, stable or representative latency (a single 958.4 ms sample says nothing about typical, worst-case, or future latency), or deterministic external-service behavior in general. PubChem is a third-party service Dock2MD does not control and can change, degrade, or become unavailable independently of anything in this repository.
- **Limitations:** single compound, single point in time, not repeated -- not a network-latency distribution, just a one-time positive existence/feasibility check. Do not conflate with any earlier, unpreserved cold-retrieval timing from prior conversational context -- this checkpoint's 958.4 ms is the only value this ledger treats as evidence, and even it is not to be extrapolated beyond "it worked, once, on this date."

### EV-PUBCHEM-007 — PubChem-resolved provenance path (mocked, not live)
- **Category:** PUBCHEM / PROV
- **Claim:** When `resolve_pubchem_sdf` is mocked to return the real, committed CID 3152 SDF content (no live network access), a full `screen` run completes with `chemistry_basis=reference_chemistry`, `ligand_source=pubchem` in every applicable output.
- **Evidence class:** VERIFIED EMPIRICALLY (offline/mocked)
- **Test:** `tests/integration/test_screen_orchestration.py::test_screen_pubchem_resolved_provenance_survives_every_output`
- **Important precision:** because the mock returns the *same* SDF text as the local `cid3152_ligand.sdf` fixture, this test demonstrates the *provenance-tracking mechanism* works correctly across the PubChem code path -- it does **not** independently demonstrate that PubChem's real, live-retrieved CID 3152 record produces numerically identical PLIP interactions to the local fixture (that would require comparing two genuinely different SDF sources, which was not done). Label any manuscript use of this fact precisely as mechanism verification, not as a chemistry-equivalence result.

### EV-PUBCHEM-101 — CID 3152 topology-level evidence (atom/bond/charge counts)
- **Category:** PUBCHEM / PRELIMINARY OBSERVATION
- **Claim:** requested items -- heavy-atom element ordering, 2D-vs-3D stereochemistry difference, 3D/local-SMILES equivalence between the local `cid3152_ligand.sdf` fixture and a live PubChem-retrieved record.
- **Evidence class:** **historical observation — not independently reproduced in this checkpoint.** No committed test or fixture performs this specific local-vs-PubChem topological comparison, and it was not performed fresh during this checkpoint (doing so rigorously -- SMILES canonicalization, stereochemistry comparison -- was judged out of scope for a documentation checkpoint that must not modify scientific source or introduce new scientific analysis). What *is* independently confirmed: the local fixture's own atom/bond counts (28 heavy atoms, formal charge 0, 2 aromatic rings/24 aromatic bonds -- see EV-REC-002, EV-PLIP-004) and that a live PubChem fetch for the same CID succeeds and returns well-formed SDF content (EV-PUBCHEM-006). The atom-mapping between them (EV-REC-002) already presupposes they describe the same molecule; this item does not add a separate, deeper structural comparison.

---

## 5. Fingerprint and Retention Evidence (EV-FP-*, EV-RET-*)

### EV-FP-001 — Canonical feature-key definition
- **Category:** FP / ARCH
- **Claim:** A fingerprint feature is `protein_chain : protein_resname+protein_resnum : interaction_type` (e.g. `A:PHE295:hydrogen_bond`); blank chain becomes the placeholder `_`.
- **Evidence class:** VERIFIED BY SOURCE INSPECTION (`src/dock2md/fingerprint.py::canonical_feature_key`) + VERIFIED EMPIRICALLY
- **Test:** `tests/unit/test_fingerprint_math.py::test_interaction_type_changes_feature_identity`, `test_protein_chain_changes_feature_identity`, `test_blank_chain_becomes_placeholder`

### EV-FP-002 — Explicitly excluded from feature identity
- **Category:** FP / ARCH
- **Claim:** Ligand atom identity, protein atom identity, distance, angle, interaction multiplicity, `vina_score`, and any weighting are all excluded from the canonical feature key.
- **Evidence class:** VERIFIED BY SOURCE INSPECTION (`fingerprint_dataset.py::build_fingerprints` only ever calls `canonical_feature_key(protein_chain, protein_resname, protein_resnum, interaction_type)` -- every other column read from a row is either unused or attached to the fingerprint as a separate, non-feature field).
- **Corroborating evidence:** EV-PLIP-002 (multiplicity collapse, concretely).

### EV-FP-003 — Jaccard similarity edge-case policy
- **Category:** FP
- **Claim:** identical sets → 1.0; disjoint sets → 0.0; both empty → 1.0; exactly one empty → 0.0; intersection=1/union=3 → 1/3 (0.3333...).
- **Evidence class:** VERIFIED EMPIRICALLY
- **Test:** `test_fingerprint_math.py::test_jaccard_identical_sets_is_one`, `..._disjoint_sets_is_zero`, `..._both_empty_is_one`, `..._one_empty_is_zero`, `..._intersection_one_union_three_is_exact_third`

### EV-RET-001 — Synthetic retention divergence example
- **Category:** RET / SYNTHETIC TEST
- **Claim (fully synthetic, not from real PLIP data):** reference = {PHE100:hydrogen_bond, SER101:hydrogen_bond, TRP200:hydrophobic}; query = {PHE100:hydrogen_bond, TRP200:pi_stacking}. Result: exact-feature retention = 1/3; residue retention = 2/3; hydrogen_bond category retention = 1/2 (0.5); hydrophobic category retention = 0.0 (real zero, reference had a feature there); pi_stacking category retention = **not applicable (`None`/blank)**, since the reference had zero pi_stacking features at all.
- **Evidence class:** SYNTHETIC TEST (exact match to the described scenario)
- **Test:** `tests/unit/test_retention_math.py::test_reference_and_residue_retention_with_interaction_type_switch`
- **Interpretation:** demonstrates concretely that residue-level retention and exact-feature retention are **not interchangeable metrics** -- TRP200's residue counts as "retained" (2/3) even though its specific interaction type switched (hydrophobic → pi_stacking), while the same switch costs it in the stricter exact-feature metric (1/3). Also demonstrates the not-applicable-vs-real-zero distinction is load-bearing, not cosmetic.
- **Explicitly not claimed:** neither retention metric is asserted, here or anywhere in the repository, to predict biological activity or binding.

### EV-RET-002 — Empty-reference and empty-query edge cases
- **Category:** RET
- **Claim:** An empty reference makes every retention fraction `None` (not applicable), including per-category; an empty *query* against a non-empty reference is a real `0.0`, not "not applicable."
- **Evidence class:** VERIFIED EMPIRICALLY (SYNTHETIC TEST)
- **Test:** `test_retention_math.py::test_empty_reference_retention_is_not_applicable`, `test_empty_query_against_nonempty_reference_is_real_zero`

### EV-RET-003 — Self-comparison sanity check
- **Category:** RET
- **Claim:** Comparing a fingerprint against itself gives Jaccard = 1.0, exact-feature retention = 1.0, residue retention = 1.0.
- **Evidence class:** VERIFIED EMPIRICALLY (SYNTHETIC TEST)
- **Test:** `test_retention_math.py::test_self_comparison_is_perfect_retention`

---

## 6. Docking-Score Selection Evidence (EV-SCORE-*)

### EV-SCORE-001 — Six-pose fixture exact scores
- **Category:** SCORE
- **Claim:** `tests/fixtures/docking_scores/1771653_six_pose.pdbqt` (real AutoDock Vina output, PubChem CID 1771653): pose 1 = -11.1, pose 2 = -10.9, pose 3 = -10.6, pose 4 = -10.2, pose 5 = -10.0, pose 6 = -8.7.
- **Evidence class:** VERIFIED EMPIRICALLY + REGRESSION BASELINE
- **Test:** `tests/unit/test_docking_score_scanner.py::test_six_pose_fixture_exact_scores`

### EV-SCORE-002 — Score-cutoff selection
- **Category:** SCORE
- **Claim:** cutoff = -10.5 on the six-pose fixture selects exactly poses 1, 2, 3.
- **Evidence class:** VERIFIED EMPIRICALLY
- **Test:** `test_docking_score_scanner.py::test_six_pose_fixture_cutoff_selects_poses_1_2_3`

### EV-SCORE-003 — Nine-pose CID 3152 cutoff selection (independent fixture)
- **Category:** SCORE
- **Claim:** CID 3152's docking file actually contains 9 poses with scores -11.8, -11.8, -11.5, -11.2, -11.2, -11.1, -11.1, -10.8, -10.4; a cutoff of -11.3 selects exactly poses 1, 2, 3.
- **Evidence class:** VERIFIED EMPIRICALLY + REGRESSION BASELINE
- **Test:** `tests/integration/test_score_selection_expensive_skip.py::test_rejected_poses_never_reach_reconstruction_or_pubchem`
- **Additional claim (same test):** rejected poses never trigger `BuildEngine.reconstruct` or `resolve_pubchem_sdf` -- score-based preselection happens strictly before any expensive reconstruction/PLIP/network work.

### EV-SCORE-004 — Top-percent rounding formula
- **Category:** SCORE
- **Claim:** `top_percent_count(count, percent) = ceil(count * percent / 100)`; verified cases: (1, 20%) → 1; (3, 20%) → 1; (10, 20%) → 2; (11, 20%) → 3.
- **Evidence class:** VERIFIED EMPIRICALLY
- **Test:** `tests/unit/test_score_selection.py::test_top_percent_count_formula` (parametrized)

### EV-SCORE-005 — Deterministic tie-breaking
- **Category:** SCORE
- **Claim:** Compound-representative ties break by identifier then pose; pose-mode ties break by score then identifier then pose.
- **Evidence class:** VERIFIED EMPIRICALLY
- **Test:** `test_score_selection.py::test_compound_representative_tie_break_is_identifier_then_pose`, `test_pose_mode_tie_break_is_score_then_identifier_then_pose`, `test_top_n_does_not_expand_to_include_ties`

### EV-SCORE-006 — External manifest takes precedence over embedded PDBQT scores
- **Category:** SCORE
- **Claim:** When `--scores-input` is given, PDBQT files are never re-scanned for scores; the manifest is authoritative.
- **Evidence class:** VERIFIED EMPIRICALLY
- **Test:** `tests/integration/test_screen_orchestration.py::test_screen_scores_input_manifest_is_the_active_score_source` -- uses a manifest with scores that are the exact inverse ranking of the six-pose fixture's real embedded scores, so which poses reach reconstruction unambiguously proves which source was active.

### EV-SCORE-007 — Malformed-manifest and malformed-PDBQT handling
- **Category:** SCORE
- **Claim:** A duplicate (identifier, pose) manifest entry, a conflicting duplicate, a malformed pose value, a non-finite score, and a missing required column are all rejected (`DockingScoreError`), invalidating the whole manifest rather than partially trusting it.
- **Evidence class:** VERIFIED EMPIRICALLY
- **Test:** `tests/unit/test_score_manifest.py` (8+ cases)

### EV-SCORE-008 — `REMARK VINA RESULT` after `ENDMDL` is correctly ignored, not misattributed
- **Category:** SCORE / SAFE
- **Claim:** The scanner tracks an `in_model` state so a stray `REMARK VINA RESULT:` line appearing after a pose's `ENDMDL` (and before any new `MODEL`) is never silently attached to the wrong pose.
- **Evidence class:** VERIFIED BY SOURCE INSPECTION (`src/dock2md/docking_scores.py:113-129`, explicit `in_model` flag with a documented rationale) + VERIFIED EMPIRICALLY (`tests/unit/test_docking_score_scanner.py::test_score_outside_model_is_ignored` currently passes).
- **Important precision:** this ledger can confirm the **current** code correctly handles this malformed-file shape, and that a dedicated regression test protects it. It does **not** independently confirm the specific historical narrative "this was a live bug discovered during testing and then fixed" -- the repository's git history (6 commits total, none isolating this specific change) does not preserve that granularity. Treat the bug-discovery narrative as **historical observation — not independently reproduced in this checkpoint**; treat the current correct, tested behavior as fully verified.
- **Also verified:** real, well-formed fixture behavior (EV-SCORE-001) is unaffected -- the six-pose fixture's scores scan correctly regardless of this edge-case handling.

---

## 7. Provenance Evidence (EV-PROV-*)

### EV-PROV-001 — Provenance model definition
- **Category:** PROV / ARCH
- **Claim:** `chemistry_basis` ∈ {`reference_chemistry`, `heavy_atom`}; `ligand_source` ∈ {`explicit_ligand`, `ligand_directory`, `pubchem`, `none`, `docking_pose`}.
- **Evidence class:** VERIFIED BY SOURCE INSPECTION (`src/dock2md/utils.py::ChemistryBasis`, `LigandSource`)

### EV-PROV-002 — Current public commands emit `reference_chemistry` only
- **Category:** PROV
- **Claim:** Every `interactions`/`screen` output row, success or failure, writes `chemistry_basis=reference_chemistry` explicitly; `heavy_atom` is never emitted by any current public command.
- **Evidence class:** VERIFIED EMPIRICALLY
- **Test:** `tests/regression/test_plip_regression.py::test_cid3152_newly_generated_csvs_have_explicit_chemistry_basis`; corroborated by `InteractionsConfig`/`ScreenConfig`'s MD-only enforcement (below).

### EV-PROV-003 — Legacy-CSV migration default
- **Category:** PROV
- **Claim:** A pre-migration interactions.csv/summary row lacking `chemistry_basis` is interpreted as `reference_chemistry` (never `"unknown"`).
- **Evidence class:** VERIFIED EMPIRICALLY
- **Test:** `tests/unit/test_interaction_provenance.py::test_legacy_row_without_chemistry_basis_interpreted_as_reference_chemistry`, `test_legacy_zero_interaction_summary_without_chemistry_basis`
- **Source:** single centralized helper, `fingerprint_dataset.py::_chemistry_basis_or_legacy_default`.

### EV-PROV-004 — Conflicting provenance within one fingerprint identity is rejected
- **Category:** PROV
- **Claim:** If interaction rows for one (identifier, pose) disagree on `chemistry_basis` or `ligand_source`, fingerprint construction raises `FingerprintDatasetError` (no first-value fallback, no majority vote).
- **Evidence class:** VERIFIED EMPIRICALLY
- **Test:** `test_interaction_provenance.py::test_conflicting_chemistry_basis_within_one_fingerprint_identity_rejected`, `test_conflicting_ligand_source_within_one_fingerprint_identity_rejected`

### EV-PROV-005 — Mixed chemistry-basis comparison is rejected; mixed ligand-source is allowed
- **Category:** PROV
- **Claim:** Comparing a `reference_chemistry` fingerprint against a `heavy_atom` one raises a clear error naming both sides' identifier/pose/basis; two `reference_chemistry` fingerprints with different `ligand_source` values (e.g. `pubchem` vs `explicit_ligand`) compare normally, with both values preserved into the output row.
- **Evidence class:** VERIFIED EMPIRICALLY
- **Test:** `test_interaction_provenance.py::test_mixed_chemistry_basis_comparison_rejected`, `test_matching_heavy_atom_comparison_allowed_internally`, `test_different_ligand_source_same_chemistry_basis_comparison_allowed`

### EV-PROV-006 — CID 3152 full-screen provenance trace, explicit ligand
- **Category:** PROV
- **Claim:** `chemistry_basis=reference_chemistry`, `ligand_source=explicit_ligand` appear correctly in every row of `interactions.csv`, `interactions.summary.csv`, `fingerprints.csv`, `comparison.csv` (query and reference columns), `screening.csv`, `retention_detail.csv`.
- **Evidence class:** VERIFIED EMPIRICALLY
- **Test:** `tests/integration/test_screen_orchestration.py::test_screen_explicit_ligand_provenance_survives_every_output`

### EV-PROV-007 — CID 3152 full-screen provenance trace, PubChem (mocked)
- **Category:** PROV
- **Claim:** Same as EV-PROV-006 but `ligand_source=pubchem`, via a mocked (offline) `resolve_pubchem_sdf`.
- **Evidence class:** VERIFIED EMPIRICALLY, offline/mocked -- **not a live PubChem validation** (see EV-PUBCHEM-007 for the precise scope of what this does and doesn't demonstrate).
- **Test:** `test_screen_orchestration.py::test_screen_pubchem_resolved_provenance_survives_every_output`

### EV-PROV-008 — `matrix.csv`/`pairwise.csv` remain provenance-free
- **Category:** PROV / KNOWN LIMITATION
- **Claim:** Neither dense export carries `chemistry_basis`, `ligand_source`, or even `vina_score` -- confirmed unchanged by the provenance checkpoint, by design.
- **Evidence class:** VERIFIED BY SOURCE INSPECTION + VERIFIED EMPIRICALLY (live `--matrix` smoke test during the provenance checkpoint)

---

## 8. Determinism Evidence (EV-DET-*)

### EV-DET-001 — Row-order-independent byte-identical outputs
- **Category:** DET
- **Claim:** `fingerprints.csv`, `screening.csv`, `retention_detail.csv` are byte-identical whether built from the original CID 3152 interaction-row order or a seeded (seed=42) shuffled copy.
- **Evidence class:** VERIFIED EMPIRICALLY
- **Test:** `tests/regression/test_determinism.py::test_fingerprint_outputs_deterministic_after_row_shuffle`
- **Basis:** real CID 3152 fixture, real PLIP, not mocked.

### EV-DET-002 — Deterministic feature-vocabulary ordering (dense matrix)
- **Category:** DET / ARCH
- **Claim:** `write_matrix_csv`'s column vocabulary is the sorted union of every feature across the exported fingerprint set -- a pure function of the fingerprint set, not of file/dict/row order.
- **Evidence class:** VERIFIED BY SOURCE INSPECTION (`fingerprint_dataset.py::write_matrix_csv` docstring + implementation: `sorted({feature for fp in fingerprints for feature in fp.features})`).

### EV-DET-003 — Pairwise matrix symmetry/diagonal/ordering
- **Category:** DET
- **Claim:** `write_pairwise_csv` produces a symmetric matrix (`M[i][j] == M[j][i]` for every pair), diagonal exactly 1.0, ordered deterministically by (identifier, pose) regardless of input order.
- **Evidence class:** VERIFIED EMPIRICALLY (updated during the evidence-integrity correction pass -- previously source-inspection-only).
- **Test:** `tests/unit/test_fingerprint_math.py::test_pairwise_matrix_symmetric_diagonal_and_deterministically_ordered` -- three synthetic fingerprints passed in an order deliberately different from (identifier, pose) sort order (`C/1, A/2, A/1`), asserting the output header/row-label order is the sorted `A/1, A/2, C/1`, the diagonal is `1.0`, every off-diagonal pair is symmetric, and two hand-computed Jaccard values (0.5 and 0.0) match.
- **Interpretation:** the symmetry/diagonal/ordering guarantee is now directly, numerically tested, not merely inferred from reading the implementation.

---

## 9. Output-Safety Evidence (EV-SAFE-*)

### EV-SAFE-001 — Existing-file blocking and collision detection
- **Category:** SAFE
- **Claim:** An existing output file blocks without `--overwrite`; two output roles pointing at the same (or `..`-equivalent) path are always rejected as a collision, regardless of `--overwrite`; unrelated files are left untouched by preflight checks.
- **Evidence class:** VERIFIED EMPIRICALLY
- **Test:** `tests/unit/test_output_preflight.py` (7 primitive-level tests)

### EV-SAFE-002 — Sibling-output atomicity (`InteractionDatasetWriter`)
- **Category:** SAFE
- **Claim:** If either `interactions.csv` or its companion `interactions.summary.csv` already exists, neither file is created/modified.
- **Evidence class:** VERIFIED EMPIRICALLY
- **Test:** `test_output_preflight.py::test_existing_interactions_csv_blocks_before_summary_written`, `test_existing_summary_csv_blocks_before_interactions_csv_created`

### EV-SAFE-003 — Fingerprint multi-output preflight ordering
- **Category:** SAFE
- **Claim:** A later-requested output (e.g. `--matrix`) that already exists blocks the whole `fingerprint` run before the first-listed output (the sparse CSV) is ever created.
- **Evidence class:** VERIFIED EMPIRICALLY
- **Test:** `test_output_preflight.py::test_fingerprint_later_output_conflict_blocks_before_sparse_csv`

### EV-SAFE-004 — Fatal upfront preflight vs. per-compound failure (ScreenEngine)
- **Category:** SAFE / FAIL / ARCH
- **Claim:** If `docking_scores.csv` already exists (with `--scores-output` and no `--overwrite`), `ScreenEngine` refuses to start any processing at all -- `BuildEngine.reconstruct` is never called even once, and `interactions.csv` never comes into existence.
- **Evidence class:** VERIFIED EMPIRICALLY
- **Test:** `test_screen_orchestration.py::test_preexisting_docking_scores_csv_blocks_before_any_processing`
- **Method note:** this test stubs `BuildEngine.reconstruct` with `monkeypatch` purely so the assertion "`reconstruct` was never called" doesn't require a real receptor -- the fault being demonstrated (upfront preflight blocking) is real, deterministic production behavior, not an injected fault.

### EV-SAFE-005 — TOCTOU limitation (architectural, not empirically demonstrated)
- **Category:** SAFE / KNOWN LIMITATION
- **Claim:** Output-safety checks use a check-then-write pattern (`Path.exists()` followed by a later `open()`), not an atomic create (`O_CREAT|O_EXCL`). Two concurrent Dock2MD processes targeting the same output path could both pass the existence check before either writes.
- **Evidence class:** VERIFIED BY SOURCE INSPECTION (`output_preflight.py`'s own docstring describes a check-based, not atomic-open, design). **No test exercises an actual concurrent race** -- this is an inferred architectural gap, not an empirically triggered failure.

---

## 10. Failure Isolation Evidence (EV-FAIL-*)

### EV-FAIL-001 — Per-compound isolation, `InteractionsEngine`
- **Category:** FAIL
- **Claim:** In a batch of one real, successful compound (CID 3152) and one synthetic compound with no matching reference ligand, the successful compound's 12 interaction rows are recorded normally; the failing compound gets `status=failed`, `failure_stage=ligand_resolution` in the summary; fingerprinting proceeds for the surviving compound and excludes the failed one (not an all-zero placeholder).
- **Evidence class:** VERIFIED EMPIRICALLY
- **Test:** `tests/integration/test_failure_isolation.py::test_mixed_batch_failure_does_not_block_successful_compound`

### EV-FAIL-002 — Per-compound isolation, `ScreenEngine`
- **Category:** FAIL
- **Claim:** Same scenario through `ScreenEngine`: `discovered_jobs=2`, `successful_jobs=1`, `failed_jobs=1`; `fingerprints.csv`/`screening.csv` contain only the surviving identifier.
- **Evidence class:** VERIFIED EMPIRICALLY
- **Test:** `test_screen_orchestration.py::test_screen_mixed_success_failure_reaches_fingerprint_and_screening`

### EV-FAIL-003 — Fatal-stage boundary is distinct from per-compound isolation
- **Category:** FAIL / ARCH
- **Claim:** see EV-SAFE-004 -- an upfront output collision is a whole-run-level fatal failure, architecturally distinct from the per-compound isolation of EV-FAIL-001/002.
- **Evidence class:** VERIFIED EMPIRICALLY, with the monkeypatch-as-convenience caveat noted in EV-SAFE-004.

---

## 11. Performance Evidence (EV-PERF-*)

**No publication-grade performance benchmark is currently preserved in the repository.** No committed test, fixture, or script measures reference-resolution, reconstruction, hydrogen-optimization, PLIP-analysis, or total-wall-time performance at any scale. Any specific millisecond figures referenced in prior conversational context (e.g., ad hoc 100-repetition microbenchmarks or per-compound single-run timings from earlier working sessions) were **not** committed as reproducible artifacts and are **historical observation — not independently reproduced in this checkpoint**. This ledger does not restate those numbers.

### EV-PERF-001 — Sequential (non-concurrent) compound processing
- **Category:** PERF / ARCH
- **Claim:** `InteractionsEngine` processes docking files with a single, plain `for` loop -- no threading/multiprocessing/async anywhere in `interactions_engine.py`.
- **Evidence class:** VERIFIED BY SOURCE INSPECTION (`src/dock2md/interactions_engine.py:330`)
- **Interpretation:** PubChem retrieval (when triggered) is therefore inherently sequential, one compound at a time, for any given run -- an architectural fact, not a timed measurement.

### Performance evidence still required

No committed benchmark exists for any of: reference-ligand resolution latency at scale, reconstruction time (MD vs. heavy-atom), hydrogen-optimization time, PLIP analysis time, or total wall time per compound, at any library size.

**Recommended future benchmark protocol** (not executed in this checkpoint):
- Two scales: 100 poses and 1,000 poses, using a real, committed (or clearly-labeled non-committed) docking library.
- Stage-separated timing: reference-ligand resolution (explicit/`--ligand-dir`/PubChem, reported separately), reconstruction (mapping + coordinate transfer + hydrogen optimization + validation, each as its own stage), temporary serialization, PLIP analysis, normalization, total wall time.
- Report mean/median/standard deviation/min/max/total per stage, plus the dominant-bottleneck breakdown.
- PubChem timing must be measured and reported separately from local compute time, with cold (network) vs. cached (in-run) retrieval clearly distinguished, and without issuing an unbounded number of live requests.
- Any such benchmark should be committed as a reproducible script/fixture (or explicitly marked as a one-time, non-reproducible external measurement) so future readers of this ledger are not asked to trust an unpreserved number.

---

## 12. Architecture Decisions (EV-ARCH-*)

### EV-ARCH-001 — `chemistry_basis` deliberately distinct from `BuildMode`
- **Claim:** `BuildMode` (`auto`/`md`/`visualization`) answers "how did `build`/`batch` reconstruct this complex" (a CLI/config concept); `ChemistryBasis` (`reference_chemistry`/`heavy_atom`) answers "what chemistry basis did an interaction-analysis dataset rely on" (a persisted scientific-provenance label). `BuildMode.MD` was deliberately not reused as the persisted label because, **at the time this decision was made**, no molecular dynamics simulation ran anywhere in Dock2MD -- calling the provenance value "md" would have overclaimed.
- **Evidence class:** ARCHITECTURAL DECISION (`src/dock2md/utils.py`, `ChemistryBasis`/`LigandSource` docstrings)
- **Correction (2026-07-19, EVIDENCE_LEDGER consistency audit):** this claim's rationale clause is now stale. DD-063 through DD-077 (§24, `EV-MD-*`) implemented a real MD subsystem -- real `gmx grompp`/`mdrun` simulations do run in Dock2MD today. Per this document's own closing policy, the claim is corrected here rather than deleted: `BuildMode.MD` remains, unchanged, a naming choice from the reconstruction-pipeline CLI (`build`/`batch`'s `--mode md` -- meaning "MD-grade chemistry-preserving reconstruction," never "run a simulation"), predating and unrelated to the later, real MD subsystem's own `dock2md md run` command and `MDWorkflowConfig`. The two are a real, potential naming collision for a reader unfamiliar with the codebase's history, not an architectural conflict -- `BuildMode.MD` was never renamed or repurposed when the real MD subsystem shipped, and no confusion has been observed between the two in the codebase itself (they are in different modules, `utils.py` vs. `md_workflow_config.py`, and never compared or interchanged). Readers of this entry should treat "MD" in `BuildMode.MD`/`ChemistryBasis` context (this section, and EV-LIMIT-011/015/017/022, EV-ARCH-002) as the reconstruction-mode sense, distinct from "MD" in `EV-MD-*`/DD-063-077 context (the real simulation subsystem).

### EV-ARCH-002 — `interactions`/`screen` are MD-only by policy, not by PLIP limitation
- **Claim:** `InteractionsConfig`/`ScreenConfig` reject any `mode` other than `md` (including `auto`), with an error explaining that PLIP can technically process heavy-atom input but that empirical testing (EV-PLIP-101) found a real, chemistry-sensitive divergence case.
- **Evidence class:** ARCHITECTURAL DECISION, grounded in EV-PLIP-101 (itself a PRELIMINARY OBSERVATION -- the policy is precautionary given the evidence, not proof that divergence is common).
- **Source:** `src/dock2md/utils.py::InteractionsConfig.__post_init__`, `ScreenConfig.__post_init__`.

### EV-ARCH-003 — Two-field provenance model (`chemistry_basis` + `ligand_source`) rather than one combined field
- **Claim:** The two fields are not fully redundant -- `chemistry_basis=heavy_atom` implies `ligand_source=docking_pose` deterministically, but `chemistry_basis=reference_chemistry` can independently pair with any of three different resolution sources, each independently useful for provenance/debugging.
- **Evidence class:** ARCHITECTURAL DECISION (design rationale from the provenance-audit checkpoint, implemented as documented above).

### EV-ARCH-004 — Transient-by-default interaction analysis
- **Claim:** `interactions`/`screen` reconstruct each compound/pose transiently (in-memory, discarded after PLIP analysis) unless `--keep-complexes`/`--keep-plip-output` is explicitly given.
- **Evidence class:** VERIFIED BY SOURCE INSPECTION (`interactions_engine.py` module docstring and `_process_one` implementation) + VERIFIED EMPIRICALLY (`test_reconstruct_writes_zero_permanent_files`-style assertions across the test suite).

---

## 13. Known Limitations Ledger (EV-LIMIT-*)

| ID | Limitation | Classification | Current impact | Future mitigation direction |
|---|---|---|---|---|
| EV-LIMIT-001 | PLIP/Open Babel residue numbering never surfaces a PDB insertion code (`canonical_feature_key` cannot encode one, since there is nothing to encode) | scientific / format | Receptors using insertion codes could have residue-identity ambiguity in fingerprints | Would require a different residue-identity source than PLIP's own numbering; not currently planned. **Corrected 2026-10-07 (DD-350):** the number is lost in PLIP's own line fixer, not in Open Babel; every insertion-coded residue becomes residue 0, and in the frozen DEKOIS thrombin dataset 18.9% of interaction rows are at residue 0 with five keys merging two residues each. **Fixed 2026-10-07 (DD-351):** PLIP reads a copy with collision-free residue numbers and the insertion code is restored in records and feature keys (`H:TRP60D`) |
| EV-LIMIT-002 | Zero-interaction compounds carry `vina_score=None` in fingerprint output (no interaction rows to read one from, and the summary schema has no vina_score column) | format/schema | Minor -- affects only genuinely zero-interaction compounds | Could add `vina_score` to the summary schema in a future additive migration |
| EV-LIMIT-003 | No persistent PubChem cache -- `PubChemLigandCache` is per-run/in-memory only | performance | Every fresh invocation re-fetches previously-seen CIDs | A persistent (disk-backed) cache is a plausible future addition |
| EV-LIMIT-004 | Sequential (non-concurrent) PubChem retrieval (EV-PERF-001) | performance | Retrieval time scales linearly with unique CIDs needing PubChem | Concurrent/batched retrieval is a plausible future addition, not currently planned |
| EV-LIMIT-005 | `write_pairwise_csv` is O(n²) in time and output size | performance | Explicit opt-in only (`--pairwise`), not run automatically, exactly because of this | None planned; documented as an explicit user choice |
| EV-LIMIT-006 | `matrix.csv`/`pairwise.csv` carry no provenance (EV-PROV-008) | format/schema | Cannot distinguish chemistry basis from these two exports alone | Would require redesigning these exports; explicitly out of scope for the provenance checkpoint |
| EV-LIMIT-007 | Current docking-input support is Vina-compatible PDBQT only | scientific / architectural | No other docking engine's output is parsed; `VinaEngineAdapter` (EV-ADAPT-003) is the only `DockingEngineAdapter` conformer, and no `--engine` CLI flag exists | The adapter protocol/boundary is now implemented (EV-ADAPT-003), not just named -- a second engine (e.g. Smina, per the multi-engine architecture audit) is the concrete next step, not yet started |
| EV-LIMIT-008 | *(Partially resolved -- kept for history, updated.)* `docking_scores.csv`'s external `vina_score` column name is retained by deliberate decision (EV-ADAPT-004), not because a generic representation doesn't exist | format/schema | Internally, every score is a fully generalized `DockingScore` (EV-ADAPT-001); only the external CSV column name is still Vina-labeled | Tracked explicitly (EV-ADAPT-004) to be revisited at the point a second engine's output would otherwise need to be written under a Vina-labeled column -- not "not scheduled" |
| EV-LIMIT-009 | *(Resolved -- kept for history.)* Score selection assumed lower/more-negative is always better (Vina convention hardcoded into `_sort_key`/cutoff comparison) | scientific | Would have misranked a docking engine using the opposite convention | Resolved by EV-ADAPT-002: ranking/cutoff now branch on `DockingScore.direction`; Vina's own selection results are unchanged (still `lower_is_better`) |
| EV-LIMIT-010 | *(Resolved -- kept for history.)* No generic score-direction abstraction existed | architectural | Same as (former) EV-LIMIT-009 | Resolved by EV-ADAPT-001 (`ScoreDirection`/`DockingScore` in `models.py`) |
| EV-LIMIT-011 | No ligand-atom-stable fingerprint identity -- `ligand_atom_ids` in `interactions.csv` are ephemeral per-run serials, confirmed to differ between MD and heavy-atom reconstruction for the same physical atom | scientific / format | Ligand-atom-aware fingerprinting is not currently reliable | Would need a stable ligand atom name/identifier column, not currently written |
| EV-LIMIT-012 | No geometry-aware (distance/angle-binned) fingerprint features | scientific | Current fingerprints are presence/absence only | Evaluated in the fingerprint-flexibility audit as "niche but legitimate"; not implemented |
| EV-LIMIT-013 | No weighting mechanism (interaction-type, residue, or critical-feature) | scientific | All features are unweighted booleans | Phased implementation (filtering → critical features → weighting) recommended, not yet started |
| EV-LIMIT-014 | Required-feature (critical-feature) screening is exact-feature only (v1) -- no residue-level requirements (e.g. "any interaction at residue X, any type") and no reference-derived requirements (e.g. "require every reference hydrogen bond, whatever they are") | scientific | A user wanting the reference-derived equivalent must read the reference's own feature breakdown from `--comparison`/`--screening` output and pass those exact features explicitly | Residue-level requirements are a natural, low-risk v2 extension (ResidueIdentity already exists); reference-derived requirements need dedicated resolution-semantics design; neither currently planned |
| EV-LIMIT-015 | No public heavy-atom interaction-analysis tier | scientific / architectural | `interactions`/`screen` remain MD-only (EV-ARCH-002) | Deferred pending broader chemistry-sensitivity evidence and a designed provenance/profile model (now partially built, EV-PROV-*) |
| EV-LIMIT-016 | No two-stage fast-prescreen → chemistry-aware-rescreen workflow | architectural | Large-library screening must currently resolve reference chemistry for every compound upfront | Designed conceptually in a prior audit; no orchestration implemented |
| EV-LIMIT-017 | Evidence base for chemistry-sensitive PLIP divergence (MD vs. heavy-atom) is small (EV-PLIP-101: N=4, one divergence) | testing/evidence | Precautionary MD-only policy is evidence-informed but not proven necessary for all cases | Broader benchmark across more compounds/categories needed before loosening or further hardening the policy |
| EV-LIMIT-018 | No publication-grade performance benchmark exists (§11) | testing/evidence | Cannot currently substantiate any specific performance claim (e.g. "N times faster") | Recommended protocol given in §11; not executed. Partly answered 2026-10-07 by `EV-BENCH-245` (reconstruction and PLIP cost per pose, harvested from 64 real `screen` manifests); and by `EV-BENCH-248` (a controlled `dock` + `screen` timing on one target, thrombin, at 100 and 401 compounds); more targets, a repeat of docking, the untimed stages, a comparison with another tool and MD are still open |
| EV-LIMIT-019 | TOCTOU race in output-preflight checks (EV-SAFE-005) | architectural | Only relevant to concurrent Dock2MD invocations targeting the same path -- not exercised by any test | Would require atomic file creation (`O_CREAT\|O_EXCL`) if ever prioritized; not currently planned |
| EV-LIMIT-020 | Interaction-type/residue feature-policy filtering (EV-POLICY-*) reduces only fingerprint vocabulary size and downstream comparison-vector size -- it does **not** reduce PLIP runtime, `interactions.csv` size, or fingerprint-construction row-scanning time, since filtering happens only after `interactions.csv` already exists, as a pure downstream view | performance / scope | A filtered fingerprint run over a large library costs the same PLIP time as an unfiltered one | None planned; explicitly, permanently by design -- `interactions.csv` is meant to remain the complete, unfiltered evidence layer (see EV-POLICY section header) |
| EV-LIMIT-021 | Required-feature screening's real-PLIP evidence (EV-REQ-010) uses the single committed CID 3152 fixture -- it demonstrates the ALL/ANY evaluation mechanism computes the expected result correctly against one real, established fingerprint, but **cannot and does not demonstrate pass/fail differentiation across genuinely different real compounds** | testing/evidence | Any claim of "correctly identifies passing vs. failing candidates across a real library" would be unsupported by current evidence | A multi-compound real-library benchmark would be needed to demonstrate genuine differentiation; not currently planned |
| EV-LIMIT-022 | *(Resolved -- kept for history.)* Dataset-native compound-identity matching (EV-IDENT-*) identity-matched `.pdbqt` reference-ligand files, but PDBQT reference-ligand *chemistry* reconstruction was not yet implemented at that checkpoint | scientific / architectural | At that time, even the 1,557 matched pairs could not proceed past identity-matching into MD reconstruction, PLIP, or fingerprinting | Implemented in a later checkpoint via embedded `REMARK SMILES` parsing -- see EV-CHEM-* (§17) and EV-LIMIT-023 for the residual scope |
| EV-LIMIT-023 | PDBQT reference-ligand chemistry reconstruction (EV-CHEM-*) only works for `.pdbqt` files carrying an embedded `REMARK SMILES` / `REMARK SMILES IDX` annotation (e.g. Meeko-prepared files) -- a `.pdbqt` reference file without this annotation is rejected outright, with no geometry-based fallback | scientific / architectural | Every one of the real dataset's 1,557 matched `.pdbqt` reference files happened to carry this annotation (EV-CHEM-002), so this limitation has zero observed impact on the one real dataset tested -- but it is not a guarantee about `.pdbqt` files from other preparation tools or pipelines | No fallback is planned by design (a silent geometry-based fallback was deliberately rejected as scientifically unreliable, per EV-CHEM-001); a `.pdbqt` reference lacking this annotation must be re-prepared with a tool that embeds it, or supplied as SDF/MOL2 instead |
| EV-LIMIT-024 | Pre-existing, unrelated reconstruction/PLIP non-determinism observed for at least one real compound (EV-HARDEN-002) -- run-to-run interaction-count variability (20-22 across 5 runs) on byte-identical input | scientific / testing | Prevalence across a real library is unknown -- observed on exactly one compound, discovered incidentally, not from a systematic search | Root-cause investigation (likely MMFF/PLIP floating-point-order sensitivity for borderline contacts) not started; not fixed in this checkpoint |
| EV-LIMIT-025 | The stable internal requirement-expression abstraction (EV-HARDEN-007) is not reachable from any CLI flag, config field, or production evaluation path | architectural | A user cannot yet express "residue engagement" / "A AND (B OR C)" / compound polar-anchor-plus-hydrophobic rules through `--require-features` -- only today's flat exact-feature ALL/ANY remains user-facing | Deliberately deferred until a second concrete use case justifies a CLI/YAML surface, per the checkpoint's explicit scope boundary -- richer syntax design not started |
| EV-LIMIT-026 | No high-level `dock2md analyze` orchestration command, and no YAML profile parsing, exist yet | architectural / product | A user must still invoke `interactions`/`fingerprint`/`screen` directly with explicit flags; there is no single docking-output-first command yet | Deliberately deferred -- the eligibility stage (EV-HARDEN-003) was the one missing stage-contract piece; every new policy/config object (FeaturePolicy, FeatureRequirement, FeatureSchema) is already a frozen, hashable dataclass built by one factory function per concept, so a future YAML loader/`analyze` command can compile onto the same validated objects the CLI already uses, without new scientific logic -- not implemented this checkpoint |
| EV-LIMIT-027 | The two-letter-element parsing fix (EV-HARDEN-001) is empirically confirmed on the real dataset only for chlorine (`Cl`) -- `Br`/`Na`/`Mg`/`Ca`/`Fe`/`Zn`/`Mn` are covered by synthetic tests using the identical mechanism, but no real compound in the tested library happened to contain one of these at a negative-charge-shifted position | testing/evidence | The fix's generality across all AutoDock two-letter element types rests on synthetic, not real-library, evidence for elements other than Cl | Would require a real dataset containing a negative-charge Br/Na/Mg/Ca/Fe/Zn/Mn atom to close; not available in the current private library |
| EV-LIMIT-028 | *(Resolved -- kept for history.)* The former external `vina_score` column name was migrated (EV-ADAPT-007) once a real second engine existed to justify it. `ScoreDirection.HIGHER_IS_BETTER` previously had no real-engine empirical coverage (only synthetic mechanism tests, EV-ADAPT-002) | scientific / format | GNINA's real `CNNscore`/`CNNaffinity` terms (EV-ADAPT-012–015) are confirmed, real, `higher_is_better` scores from an actual docking engine, not synthetic records | Closed -- `HIGHER_IS_BETTER` ranking/cutoff/selection is now confirmed against real GNINA output, not only synthetic test records |
| EV-LIMIT-029 | rDock/rxDock native-chemistry trust (EV-ADAPT-009/010) is empirically confirmed on exactly ONE real system (PDB 1YET/geldanamycin bound to Hsp90) | scientific / testing | Cannot be read as "rDock/rxDock output is always trustworthy chemistry" for every compound/system -- only this one has been directly checked against an independent reference | A broader real-library validation (multiple real 1YET-style redocking systems, ideally spanning different chemotypes) would be needed before a stronger claim is supportable; not currently planned |
| EV-LIMIT-030 | A multi-record rDock/rxDock SD/SDF file containing more than one distinct compound identity is rejected outright, with no fallback to process the distinct compounds separately | architectural | A user whose rDock/rxDock workflow concatenates multiple ligands' results into one SD file cannot feed it to Dock2MD as-is -- it must be split into one file per compound first | Deliberate: safely supporting mixed-identity files would require rewriting the one-file-one-compound assumption threaded through `interactions_engine.py`'s discovery/identity/eligibility logic -- out of scope for this checkpoint; not currently planned |
| EV-LIMIT-031 | `--scores-input` manifest support for `--engine rdock` (falling back to the active engine's own identity when a manifest omits `docking_engine`/`score_name`/`score_direction`/`score_units`) is implemented and unit-tested but not empirically exercised against a real rDock manifest file end-to-end | testing/evidence | The fallback-default mechanism itself is verified by source inspection and synthetic construction, not a real rDock `--scores-input` workflow | Would require a real rDock manifest-CSV workflow to close; not available/exercised in the current fixture set |
| EV-LIMIT-032 | Smina's "raw MODEL order is always rank order" and GNINA's "raw MODEL order matches CNNscore rank, not minimizedAffinity rank" (EV-ADAPT-012) are both empirically confirmed on exactly ONE real redocking run each (CID 3152, 5 modes/poses, Smina 2020.12.10 and GNINA v1.1 CPU-only) | scientific / testing | Cannot be read as a guarantee across every Smina/GNINA version, docking-box configuration, or compound -- only this one real run per engine has been directly inspected | A broader real-library validation (multiple real redocking runs, ideally spanning different compounds and Smina/GNINA versions) would strengthen this claim; not currently planned. Dock2MD's own design does not rely on this being universally true regardless -- GNINA ranking is always computed explicitly (never trusting raw order for any primary-score choice), and Smina's own atom-parsing/score-scanning would simply need a re-ranking pass added if a future real fixture ever contradicted the current finding |
| EV-LIMIT-033 | `--scores-input` manifest support for `--engine smina`/`gnina` is implemented (inherited generically from the same `docking_scores.py::read_score_csv` mechanism as rDock/Vina) but not empirically exercised against a real Smina/GNINA manifest file end-to-end | testing/evidence | The fallback-default mechanism itself is verified by source inspection and synthetic construction (shared code path with EV-LIMIT-031), not a real Smina/GNINA `--scores-input` workflow | Would require a real Smina/GNINA manifest-CSV workflow to close; not available/exercised in the current fixture set |
| EV-LIMIT-034 | `DockingUnit`'s `entry_index` (DD-036) has no representation in the `--scores-input`/`--scores-output` CSV schema -- a manifest-mode row resolved via `resolve_docking_file` always gets `container_entry=None` regardless of what a future container-backed engine's own scan actually found | architectural | A future container-backed engine (e.g. Glide) cannot round-trip a specific container entry through a `--scores-output`-then-`--scores-input` manifest workflow -- only the direct (non-manifest) scan-and-select path threads `container_entry` correctly | Deliberate, minimal scope for this checkpoint: no container-backed adapter exists yet to exercise this gap concretely, so no manifest-schema change was speculatively designed against an untested indexing scheme. Would require a real container-backed adapter's real `entry_index` semantics to be known first (see DD-036's own scope note) before a manifest column could be added correctly; not currently planned |
| EV-LIMIT-035 | `DirectoryMatcher.find()`'s multi-match disambiguation (`exact_stem_matches`, comparing the docking file's own `.stem` against candidate reference-ligand filenames) is unaffected by container-backed identity and still compares the CONTAINER's physical filename stem, not a per-entry identity, when more than one reference-ligand file matches the same resolved identity | architectural | For a future container-backed engine, two container entries resolving to the same compound identity would both compare against the container's one shared filename stem for this specific disambiguation tie-break, which cannot usefully distinguish them | Not exercised by any currently implemented (file-backed) engine, where this scenario cannot arise (one physical file always is one compound). Left unresolved pending a real container-backed adapter to determine whether this tie-break needs a per-entry equivalent at all; not currently planned -- now directly applicable to Glide (EV-LIMIT-035 was written speculatively; Glide is the first real adapter it applies to) |
| EV-LIMIT-036 | Glide's `--fetch-pubchem`/`--identifier-source pubchem` support (inherited generically from `InteractionsEngine._resolve_cid`) extracts a candidate CID from the CONTAINER's own filename, not the resolved compound identity/title -- e.g. it would look for a CID marker in `PC1_chunk_00004_htvs_pv.maegz`, never in `ZINCfc000001oqML` | architectural | For a real Glide file, this will simply never resolve a CID (harmless no-op) UNLESS the container's own filename happens to contain a CID-shaped marker, in which case every compound in the container would incorrectly share that one CID lookup | Not fixed this checkpoint: no real Glide fixture uses PubChem CIDs (this one uses ZINC IDs), so the gap is real but unexercised/low-risk in practice. Fixing correctly would mean rewiring `_resolve_cid` to take the resolved identity instead of `dock_file` for every engine, a broader behavior change out of scope for "smallest defensible" without evidence it matters for real Glide usage; not currently planned |
| EV-LIMIT-037 | `--ligand-dir` with `--engine glide` was NOT exercised by a dedicated end-to-end test this checkpoint -- verified only by source-inspection tracing (the `DirectoryMatcher.find(dock_file, identity=identifier)` fix already threads the correct, adapter-computed Glide identity through, independent of the container's own filename, so a real match should work) | testing/evidence | The identity-aware match logic itself is real and tested generically (DD-036's `identity=` fix), but no real Glide-plus-reference-ligand-directory fixture/test exists to confirm this specific combination end-to-end | Would require building an additional real reference-ligand-directory fixture for one or more of the committed Glide identities; not currently planned given the native-chemistry path (the realistic default for Glide) is already validated end-to-end (EV-ADAPT-018) |
| EV-LIMIT-038 | Glide discovery/scan/parse performance (EV-ADAPT-018/019) is measured directly on a real ~50,000-block (~10%) slice and EXTRAPOLATED linearly to the full real ~490,000-entry file's scale (~129s full discovery [pass 1 + selective chemistry-signature pass 2], ~808MB peak memory) -- cross-checked against an independent, direct (non-extrapolated) full-file measurement from a dedicated audit fork (62.2s + 75.9s = 138.1s), which is consistent with, though not identical to, the extrapolation | scientific / testing | The two numbers (own extrapolation vs. independent direct full-file measurement) agree closely (129s vs 138.1s) but were produced by two separate runs/methodologies, not a single canonical full-file benchmark committed to the test suite | A single, directly-measured, reproducible full-file benchmark would require a multi-minute, resource-intensive run not suited to a committed CI-run test suite; not currently planned. The current cross-check (two independent measurements agreeing within ~7%) is treated as reasonable confidence, not proof |
| EV-LIMIT-039 | Glide's `provides_native_chemistry=True` (DD-037) is validated via INTERNAL consistency only (RDKit sanitization succeeding, correct real formula/charge on real entries) -- unlike rDock/rxDock's `True` (EV-ADAPT-009/010), which was cross-validated against an INDEPENDENT reference ligand on a real system (PDB 1YET) | scientific | Cannot be read as having the same evidentiary strength as rDock's native-chemistry trust claim -- no independent reference ligand exists for any compound in the real Glide fixture to cross-check against | Would require an independently-sourced reference ligand for at least one real Glide-docked compound (e.g. a known ZINC compound's canonical structure from a public database) to close; not currently planned |
| EV-LIMIT-040 | Glide's chemistry-signature identity discriminator (DD-037) assumes a `(title, atom_count)` collision always resolves into a SMALL number of distinct chemical structures -- confirmed EXACTLY 2 in all 12,883 real differing groups found by the full-file audit (never 3+) -- but this is an empirical observation on ONE real file, not a proven upper bound; the `#2`/`#3`/... suffix mechanism itself is generic (handles any count), but has only been exercised by real data up to 2 distinct structures per group | scientific | Cannot rule out a real file where one (title, atom_count) pair covers 3+ chemically distinct structures -- the mechanism should handle it correctly (untested for 3+, but structurally no different from the 2-variant case already covered), just not empirically confirmed | Would require a real file exhibiting 3+ chemically distinct structures under one (title, atom_count) pair to close; not found in the one real file audited so far; not currently planned |
| EV-LIMIT-041 | AutoDock4's `.dlg` output was only audited/self-generated for ONE real compound at ONE GA configuration (`ga_run 20`, `rmstol 2.0`) against the established real CID 3152 receptor -- not cross-validated on a second real compound, a different `ga_run` count, a different `rmstol`, or a real duplicate/ambiguous-identity multi-file case | scientific / testing | Real findings (raw-order-not-rank-order, the DOCKED:-prefix format, the cluster-representative-section atom-type corruption, Ki unit auto-scaling) are confirmed on exactly this one real run, not a broader real-library sample | A broader real-library validation (multiple real compounds, ideally spanning different `ga_run`/`rmstol` DPF configurations) would strengthen this claim; not currently planned. Duplicate-identity handling itself is unmodified, generic, existing machinery (shared with every file-backed engine), not AutoDock4-specific logic requiring its own new validation |
| EV-LIMIT-042 | AutoDock4-specific ligand preparation (AutoDockTools/MGLTools' `prepare_ligand4.py`, or the modern `meeko` equivalent -- the traditional real AD4 input-prep path, producing Gasteiger-charge-assigned, AD4-atom-typed PDBQT) was not exercised. The real audit/fixture reused an already-Vina-prepared PDBQT as AutoDock4's ligand input, which worked correctly, but a from-scratch AD4-native preparation was not tested | scientific / testing | Cannot rule out a real AD4-native-prepared ligand PDBQT exposing a genuinely different real ATOM-line format/column layout than what was tested here (though the DOCKED: section's format is AutoDock4's OWN output convention, not the input's, making this a lower-risk gap than it might first appear -- the docking LOG format is controlled by AutoDock4 itself regardless of how the input ligand was prepared) | Would require a real AutoDockTools/MGLTools- or meeko-prepared ligand, docked via the same real AutoDock4 binary, to close; not currently planned |
| EV-LIMIT-043 | `--scores-input`/`--scores-output` manifest round-trip and `--ligand-dir` matching were not separately exercised end-to-end for `--engine autodock4` with a dedicated test beyond the generic score-selection/audit-CSV tests already run | testing/evidence | The underlying mechanisms are unmodified, generic, already-tested machinery shared with every other engine (same code path as rDock/Smina/GNINA/Vina) -- low risk, but not independently confirmed for AutoDock4 specifically | Would require a dedicated real AutoDock4 manifest-CSV / ligand-directory workflow test to close; not currently planned given the shared, already-validated generic mechanism |
| EV-LIMIT-044 | *(Superseded -- kept for history.)* GNINA has no installed binary anywhere on the audit machine (confirmed via `conda list`/filesystem search) -- every GNINA-specific receptor/ligand-preparation and execution-CLI claim in the docking-execution input/preparation audit (EV-PREP-003/012) is INFERRED from its smina/vina lineage, not independently verified. **Superseded first by `EV-RUN-009`** (a real GNINA v1.1 binary acquired and executed; `GninaRunner`'s command construction confirmed CORRECT as-is against it, CPU-only, no GPU available at that time) **and further by DD-195** (`docs/DESIGN_DECISIONS.md`), which ran the real, current GNINA v1.3.3 CUDA release (`gnina.cuda12.8.static`) on a real GCP L4 GPU VM at production scale -- 8,420 real CNN-rescoring calls across 21 real targets, confirmed GPU utilization via continuous `nvidia-smi` sampling, zero binary-level failures across a full C=1-to-20 concurrency sweep. GNINA's real CLI does not diverge from Smina's lineage in any way that affected either the receptor/ligand input handling or the frozen production command. See DD-195 for the scope note on what this does and does not cover (rescoring of existing poses, not independent GNINA pose search/docking; see also the corresponding update in `docs/PUBLICATION_READINESS.md`). | scientific / testing | None remaining for the concern this entry originally raised (CLI/flag divergence from Smina's lineage) -- closed by real execution, not by further inference | Closed. No further action planned. |
| EV-LIMIT-045 | The real, reproduced `rbcavity` segfault on a generic-obabel-converted MOL2 for the real `Final.pdb` receptor (EV-PREP-004) has an unisolated root cause -- confirmed receptor-dependent (the repo's existing 1YET fixture converts and runs cleanly) but the specific structural property of `Final.pdb` that triggers it is unknown | scientific | Cannot rule out other real receptors exhibiting the same failure via the same generic-obabel MOL2 conversion path; a blanket "obabel MOL2 is safe for rDock" assumption is disproven, but the actual failure boundary is not yet characterized | Would require deeper investigation (e.g. bisecting `Final.pdb` by residue range, or comparing rDock's own official receptor-preparation utility output against the generic-obabel MOL2 atom-by-atom) to close; not currently planned. In the interim, a pre-execution `rbcavity` validation gate is the recommended mitigation (see DD-046), not a fix |
| EV-LIMIT-046 | The real `Final.pdbqt`'s original preparation tool and partial-charge model are unknown -- its charge sum (-107.3) matches neither a real obabel-Gasteiger conversion (~0) nor a real Meeko-default conversion (~-11) of the same real `Final.pdb` | scientific | The receptor's own charge-assignment provenance cannot be verified or reproduced from the file alone; any future benchmark reusing `Final.pdbqt` as-is inherits an unverifiable charge-model claim | Would require either the original preparation tool/log (not available) or accepting a documented re-preparation (e.g. via Meeko) as the new provenance-verified baseline; not currently planned |
| EV-LIMIT-047 | The real `smiles.xlsx` fixture (14 rows) is chemically pristine and exercises none of the tabular-library audit's required failure modes (invalid/missing SMILES, duplicate/missing identifiers, salts, charged species, unspecified stereochemistry) -- those edge-case policies (EV-PREP-011) are validated only via targeted synthetic constructions, not real library data | scientific / testing | A real, "messy" compound-library table (the kind a real screening campaign would actually supply) could still surface a failure mode or interaction between failure modes not exercised by either the real 14-row file or the synthetic single-issue constructions tested here | Would require a real, messier tabular ligand library to close; not currently available; not currently planned |
| EV-LIMIT-048 | *(Resolved 2026-08-16 -- kept for history, and because what it was hiding matters more than the entry itself.)* `validation/schema/system.schema.json` (`schema_version` 1.1.0) sets `additionalProperties: false` and never declares an `evidence` property, but five corpus entries (VAL-002, VAL-006, VAL-013, VAL-014, VAL-015) carry an `evidence:` block recording completed MD runs. `tests/unit/test_validation_asset_schema.py::test_every_corpus_entry_still_validates_against_the_system_schema` therefore fails with `ValidationError: Additional properties are not allowed ('evidence' was unexpected)` | format/schema | One always-failing unit test. The corpus is authoritative over the schema (CLAUDE.md §2), so this is schema drift behind the data, not bad data -- but while it fails, the schema test cannot catch a *real* corpus-shape regression | Declare `evidence` in the system schema (with the sub-shape the five entries already use) and bump `schema_version`. Deliberately NOT fixed at discovery time: found incidentally during DD-165 (workflow YAML UX), and editing validation infrastructure from a YAML-UX change would widen that change for no reason. Belongs to the validation-framework work stream. **Resolved 2026-08-16** (schema 1.2.0, corpus `schema_version` bumped to match, which `test_corpus_declares_the_system_schema_version_it_was_authored_against` enforces). `evidence` is keyed by a `^md_[a-z0-9_]+$` **pattern** rather than an enum of the two kinds in use, specifically so the in-flight DD-151 v2 campaign's eventual `md_protocol_v2` record does not recreate this entry. **What it was hiding:** `jsonschema.validate` reports only the FIRST error, so the single `evidence` violation masked three more, all on VAL-010's `known_interactions` -- an undeclared `occupancy`, `type: hydrogen_bond` where the enum says `hbond`, and `source: md_v1_own_run` against an enum of exclusively external provenance. The recorded debt was "1 schema-drift issue"; it was 4. A one-error-at-a-time reading of a strict schema systematically understates drift, so the fix was verified with `iter_errors` across every entry rather than by re-running the test until it went green |
| EV-LIMIT-049 | Six corpus tests are universally quantified over every corpus system but encode a ligand-bearing assumption, so VAL-014 (AlphaFold apo carbonic anhydrase, the corpus's only apo and only predicted system) fails all six: `test_no_system_fails_or_errors_any_oracle[VAL-014]` (`assert 'skipped' == 'pass'`), `test_every_implemented_builder_runs_on_every_system[VAL-014]` (`VAL-014 exercised only ['EP-6']`), and `test_o1_stays_on_the_heavy_atom_basis_for_every_system[VAL-014]`, `test_every_systems_reference_agrees_with_its_own_ccd_entry[VAL-014]`, `test_every_branch_preserves_stereochemistry_for_every_system[VAL-014]` plus the unparametrized `test_val012_is_the_corpus_stereochemically_hardest_ligand` (all four: `entry_points.BranchUnavailable: VAL-014 declares no canonical_reference`) | testing/evidence | Six always-failing unit tests that assert a *product* defect where none exists. VAL-014's own `selection_rationale` in `validation/corpus.yaml` states the intended behaviour explicitly -- "EP-6 builds successfully; all three oracles skip with recorded reason (no canonical_reference), verdict = skipped, which is correct behaviour" -- so the tests contradict the corpus, which is authoritative. Not an `open_defects` entry: that field asserts Dock2MD is wrong and the oracle right, and requires a repairing DD; here the oracle is right and the *test's* quantifier is wrong | Give the corpus tests an explicit legitimate-skip treatment for ligand-free systems (a declared apo exemption keyed off absent `canonical_reference`, not a blanket skip that would also swallow a real missing reference), so a genuine VAL-014 regression is still distinguishable from its designed apo-ness. Same deliberate deferral as EV-LIMIT-048 -- validation-framework work stream, not DD-165. **Resolved 2026-08-16.** The exemption is DECLARED (`ligand_free: true` on VAL-014, a new schema-1.2.0 boolean) rather than inferred from the absent reference, because inferring it would auto-exempt a ligand-bearing system that silently LOST its reference -- converting exactly the regression these tests exist to catch into a skip. `test_ligand_free_declaration_matches_the_manifests` asserts declaration and manifest agree in BOTH directions, so neither can drift alone. Ligand oracles now parametrize over `LIGAND_BEARING_IDS`; the apo system keeps a real floor (`>= 1` builder, not zero) and its `skipped` outcome is accepted only where declared, with `fail`/`error` still fatal for every system alike. Verified by mutation, not by a green run: deleting the declaration reproduces the original 6 failures plus the new guardrail (7), and falsely declaring a ligand-bearing system (VAL-012) fires the opposite direction -- so the exemption is load-bearing on the declaration rather than a blanket skip |

| EV-LIMIT-050 | GNINA's default CNN ensemble (backing the `CNNscore`/`cnn_scoring rescore` term this project reads via `GNINA_METRIC_TERMS`, DD-195's real production path) is trained on CrossDocked2020 v1.3 (+ ReDocked2020), whose receptor structures are PDBbind-derived. A read-only overlap audit of the real, public `crossdocked_set_ids.txt` (`gnina/models`, GitHub) found **all 21** of a real 21-target DEKOIS validation corpus's target proteins present in CrossDocked2020's receptor pool -- 17/21 at the exact crystal-structure level, 4/21 (thrombin, p38-alpha, gr, hiv1pr) at same-protein-different-structure level. This is structural/protein-level training exposure, confirmed by exact PDB-ID and corrected-UniProt-mnemonic search, not DEKOIS2 activity-label leakage (CrossDocked2020/ReDocked2020 carry no DEKOIS2 active/decoy label pairs; no primary source lists DEKOIS2 as a GNINA training set) | scientific | Any ranking arm or benchmark comparison built on this project's GNINA `CNNscore` term against this specific 21-target corpus should be read with the caveat that GNINA's scorer has documented prior exposure to every target protein's binding-site geometry (via a different bound ligand); a "CNNscore generalizes well on unseen structures" reading and a "CNNscore has memorized these pockets" reading are not distinguishable from this benchmark alone | Would require testing on target proteins independently confirmed absent from CrossDocked2020/ReDocked2020 to disentangle generalization from structural memorization; not currently planned. See `docs/validation/GNINA_CROSSDOCKED2020_OVERLAP_AUDIT.md` for the complete methodology and per-target evidence table, and `docs/manuscript/LIMITATIONS_VALIDATION.md` for the corresponding manuscript-facing statement (present on the `worktree-d4-cscs-impl` branch as of this writing, not yet merged to `main`) |
| EV-LIMIT-051 | The DD-232 reference-path check voids p38-alpha (Jaccard 0.875) for a reason that is not a coordinate difference. The two fingerprint paths treat a pose file's explicit hydrogens differently: `reference_resolution` keeps the crystal SDF's own hydrogens, while the library path re-places them during reconstruction. In p38-alpha that turns the piperidine N–H toward ASP168 (H…O 2.46 Å, 141° against 3.56 Å, 68°) and adds one hydrogen bond. Measured benign elsewhere: 20 of 21 targets give exactly 1.0 | methodological | p38-alpha is excluded from the Experiment B enrichment analysis, as DD-232 pre-registered. No other target is affected | **Prospective only** (decided 2026-09-24): do not change the reference path during the frozen Experiment B campaign, because it would re-baseline every reference fingerprint. For the next campaign, decide before any data exist whether both paths should place supplied hydrogens the same way |
| EV-LIMIT-052 | Three Open Babel calls and the dispatch transfers still run without a timeout (#118 closed with these as known gaps): (1) `filter`, which has no docking step and so no `docking.timeout`; (2) `validate-docking`'s `--dock-ligand` load and (3) its geometry-perception path for automatic mode, which also have no `docking.timeout` in scope; (4) `dispatch/transfer.py` rsync/tar-over-ssh | operational | A pathological input to `filter`/`validate-docking` can still hang that one command. A hung transfer is a network failure, not a compute hang | (1)-(3) would need a new config key, and the owner decided (2026-09-24) not to add a second timeout knob unless the existing value is genuinely unreachable and the new key's relation to `docking.timeout` is obvious. (4) is in the frozen dispatch layer: record only |
| EV-LIMIT-053 | The nightly `tests-full` runs real-binary tests against CI builds of the external tools (conda-forge vina 1.2.5, which reports `36dd023-mod`, and smina 2020.12.10 `hecca717_2`; GROMACS 2026.3-conda_forge once added), not the production builds (Debian vina v1.2.5; GROMACS 2026.3 built from source with GPU support disabled, where the conda-forge build has OpenCL). Many GROMACS tests also need untracked data fixtures that CI does not have | testing scope | A green nightly shows the code path runs end to end against real binaries. It is **not** scientific validation, and must not be cited as evidence that a result reproduces. Skips caused by missing untracked data are reported separately from missing binaries (#119) | Recorded 2026-09-24. Keep production pins in `tests-full.yml`, and update both together when a production tool is upgraded |

**Measurement basis for EV-LIMIT-048/049 (2026-08-12).** Both were
reproduced by direct run, not inherited from a prior report. Full
`pytest -m "not slow"` in a throwaway detached worktree at commit
`66208bd` (DD-165 addendum 3) gave **7 failed, 3121 passed, 26 skipped,
103 deselected** in 9m10s; the same two test modules run at the
`main` merge-base `4dd0662` gave the **identical 7 failures**, which is
what establishes them as pre-existing and independent of DD-165. The
7 are exactly EV-LIMIT-048 (1) plus EV-LIMIT-049 (6). Both runs used
`PYTHONPATH=$PWD/src` -- see the editable-install trap in `AGENTS.md`
§"Running the test suite", without which a run from any worktree
silently measures a different checkout's source.

**Closure basis (2026-08-16).** Both entries were repaired in a single
scoped change touching only `validation/schema/system.schema.json`,
`validation/corpus.yaml`, and the two test modules -- no production
source. `tests/unit/test_validation_asset_schema.py` and
`tests/unit/test_validation_corpus_systems.py` go from 7 failed to
**126 passed**. The repair deliberately did NOT extend to the question
VAL-010 raises and the new `source: md_v1_own_run` enum value now makes
explicit: `known_interactions` has **zero code consumers today**, so a
contact recorded from our own Protocol v1 run is inert metadata rather
than an oracle expectation, and the circularity is latent rather than
active. Both the schema description and VAL-010's own note now state
the constraint on whoever writes the first consumer -- an own-run
contact describes what we produced and can never be evidence that what
we produced is right. That is a guardrail on future work, not a claim
that anything is currently wrong, and it is recorded here rather than
acted on because acting on it would mean designing an oracle nobody has
asked for.

---

## 14. Feature-Policy Evidence (EV-POLICY-*)

Interaction-type/residue fingerprint filtering, implemented as a
corrected-and-approved checkpoint following the fingerprint-flexibility
audit (§12 of that audit: Option B -- interaction-type filtering +
residue inclusion/exclusion filtering). Required-feature (exact-feature
only) screening is now implemented as a later, separate checkpoint --
see §15 (EV-REQ-*). Weighting, geometry-aware, and ligand-atom-aware
fingerprints, plus residue-level and reference-derived required-feature
requirements, remain deferred (EV-LIMIT-013/EV-LIMIT-014, updated).

**No feature policy is presented as scientifically superior to
another.** Restricting the fingerprint feature universe to a subset of
interaction types or residues answers a different, narrower analysis
question than the full, default fingerprint -- it is not a claim that
the restricted view is more biologically relevant, more accurate, or
a better default. Which policy is appropriate is analysis-question-
dependent and is a choice left to the user, not a recommendation made
by this ledger.

### EV-POLICY-001 -- FeaturePolicy self-validating structural invariants
- **Category:** POLICY
- **Claim:** `FeaturePolicy.__post_init__` rejects, unconditionally regardless of caller: empty `interaction_types`, unrecognized interaction types, an unrecognized `residue_mode`, `unrestricted` with a nonempty `residues` set, `include`/`exclude` with an empty `residues` set, and non-`ResidueIdentity` members of `residues`.
- **Evidence class:** SYNTHETIC TEST (`tests/unit/test_feature_policy.py`, 7 direct construction tests, one per invariant, plus a `FeaturePolicy.default()` clean-construction check).

### EV-POLICY-002 -- Canonical `feature_policy` grammar determinism
- **Category:** POLICY
- **Claim:** `policy_string` is `"types=<* | sorted,comma-joined>;residues=<* | sorted,comma-joined | !sorted,comma-joined>"`, independent of CLI input order or duplicate values.
- **Evidence class:** SYNTHETIC TEST (grammar-specific tests for the default/`*` form, a restricted sorted-types form, an include-residues form, and an exclude-residues `!`-prefixed form; a duplicate/order-canonicalization test for interaction types).

### EV-POLICY-003 -- `feature_policy_id` deterministic SHA-256 derivation
- **Category:** POLICY / DET
- **Claim:** `policy_id` is `"fp_"` + the first 12 hex characters of `sha256(policy_string.encode("utf-8"))` -- never Python's randomized `hash()`.
- **Evidence class:** VERIFIED BY SOURCE INSPECTION (`fingerprint.py::FeaturePolicy.policy_id`) + SYNTHETIC TEST (recomputes the expected ID independently and asserts equality; asserts the `fp_` prefix and 12-hex-character length).

### EV-POLICY-004 -- Closed-universe interaction-type exclusion canonicalization
- **Category:** POLICY
- **Claim:** An exclude-form interaction-type policy resolves to the same effective `interaction_types` set (and therefore the same `policy_string`/`policy_id`) as an equivalent include-form policy, because `KNOWN_INTERACTION_TYPES` is a closed, finite, 8-member universe.
- **Evidence class:** SYNTHETIC TEST (constructs an "exclude hydrophobic" policy and an "include the other 7 types" policy directly and asserts identical `policy_string`/`policy_id`; also demonstrates a deliberately non-equivalent include/exclude pair to make the distinction explicit).
- **Architectural note:** this canonicalization guarantee does **not** extend to residues -- see EV-POLICY-015.

### EV-POLICY-005 -- `ResidueIdentity`/`parse_residue_key`
- **Category:** POLICY
- **Claim:** `parse_residue_key` parses `"chain:RESNAME_RESNUM"` tokens (e.g. `"A:PHE295"`, `"_:PHE100"`), uppercasing chain/resname, rejecting a numeric-only residue segment (e.g. `"A:295"`), an empty chain, a missing/extra `:`, and internal whitespace. Negative residue numbers are accepted (same precedent as `canonical_feature_key`). No insertion-code support -- same root cause as EV-LIMIT-001 (PLIP/Open Babel residue numbering never surfaces one).
- **Evidence class:** SYNTHETIC TEST (valid parse + case normalization, blank-chain placeholder, negative resnum, and 4 distinct malformed-input rejections) + VERIFIED BY SOURCE INSPECTION (a direct test confirms `parse_residue_key("A:PHE295")`'s string form matches the residue portion of the real canonical feature key `A:PHE295:hydrogen_bond`).

### EV-POLICY-006 -- `resolve_feature_policy` CLI-context normalization
- **Category:** POLICY
- **Claim:** Rejects giving both the include and exclude form of either dimension; case-normalizes interaction-type/residue input before validation; resolves an exclude-form policy to the closed-universe effective allow-set; defaults to `FeaturePolicy.default()` when no flags are given.
- **Evidence class:** SYNTHETIC TEST (mutual-exclusion rejection for both dimensions, unknown-type rejection, malformed-residue rejection, case-insensitivity, exclude-to-allow-set resolution, and both residue modes).

### EV-POLICY-007 -- `InteractionFingerprint` feature-policy provenance validation
- **Category:** POLICY / PROV
- **Claim:** `feature_policy_id`/`feature_policy` are required, keyword-only fields; a blank value in either, or a `feature_policy_id` that is not the SHA-256-derived hash of the accompanying `feature_policy` string, is rejected at construction.
- **Evidence class:** SYNTHETIC TEST (blank-ID rejection, blank-string rejection, ID/string mismatch rejection).

### EV-POLICY-008 -- `require_matching_feature_policy` comparison gate
- **Category:** POLICY / PROV
- **Claim:** Two fingerprints with matching `feature_policy_id` compare without error; two with differing `feature_policy_id` are rejected, naming both sides' identifier/pose/`feature_policy`/`feature_policy_id`.
- **Evidence class:** SYNTHETIC TEST.

### EV-POLICY-009 -- CID 3152 real-PLIP filtering baselines
- **Category:** POLICY
- **Claim:** Under `FeaturePolicy.default()`, CID 3152 retains exactly the established 8 canonical features (unchanged regression) with `feature_policy_id` equal to `FeaturePolicy.default().policy_id` and `feature_policy == "types=*;residues=*"`. Under an `interaction_types={"hydrogen_bond"}` policy, the result is exactly `{A:PHE295:hydrogen_bond}`. Under an `interaction_types={"pi_stacking"}` policy, the result is exactly `{A:TRP286:pi_stacking, A:TRP86:pi_stacking}`.
- **Evidence class:** VERIFIED EMPIRICALLY (real PLIP throughout, `tests/regression/test_plip_regression.py`, committed CID 3152 fixture).

### EV-POLICY-010 -- `interactions.csv` byte-identity across default and filtered fingerprint runs
- **Category:** POLICY
- **Claim:** Running `build_fingerprints()` twice against the same `interactions.csv` -- once with the default policy, once with a hydrogen-bond-only policy -- leaves `interactions.csv` byte-identical before and after both calls.
- **Evidence class:** VERIFIED EMPIRICALLY (real CID 3152 fixture; direct before/after byte comparison of the file on disk).

### EV-POLICY-011 -- `fingerprint`/`screen` policy-equivalence
- **Category:** POLICY
- **Claim:** Given the identical `interaction_types={"hydrogen_bond"}` policy, standalone `fingerprint` and `screen` (which internally delegates to the same `FingerprintEngine`/`build_fingerprints()` path) produce byte-identical `feature_policy`/`feature_policy_id`/`.features` for CID 3152.
- **Evidence class:** VERIFIED EMPIRICALLY (real CID 3152 fixture, real `ScreenEngine`/`FingerprintEngine` runs, `tests/integration/test_feature_policy_orchestration.py`).

### EV-POLICY-012 -- Filtered-fingerprint determinism after interaction-row shuffle
- **Category:** POLICY / DET
- **Claim:** Under an active hydrogen-bond-only policy, `fingerprints.csv`/`screening.csv`/`retention_detail.csv` are byte-identical regardless of `interactions.csv` row order.
- **Evidence class:** VERIFIED EMPIRICALLY (real CID 3152 fixture, `tests/regression/test_determinism.py`, extending the existing unfiltered shuffle-determinism test).

### EV-POLICY-013 -- Reference-policy-empty validation
- **Category:** POLICY
- **Claim:** `validate_reference_not_policy_emptied` allows an empty reference fingerprint when the reference's original summary status was `zero_interactions` (a pre-existing data fact, unrelated to any policy) but rejects an empty reference fingerprint when the original status was `ok` (the active policy filtered away real interactions), before any comparison/screening/retention-detail output is written. `find_reference` itself remains identity-only, uncoupled from this check.
- **Evidence class:** SYNTHETIC TEST (both branches, unit-level, `tests/unit/test_feature_policy.py`) + VERIFIED EMPIRICALLY (a real `screen` run against the real CID 3152 fixture with a `salt_bridge`-only policy -- CID 3152 has zero real salt-bridge interactions -- confirms the rejection fires at the `screen` orchestration level, `tests/integration/test_feature_policy_orchestration.py`).

### EV-POLICY-014 -- `write_pairwise_csv` provenance-homogeneity gate
- **Category:** POLICY / PROV
- **Claim:** `write_pairwise_csv` now requires every fingerprint in the input collection to share one `chemistry_basis` and one `feature_policy_id` before writing any row -- closing a gap that existed **before this checkpoint**: `write_pairwise_csv` never called `require_matching_chemistry_basis` (confirmed by direct source inspection during the fingerprint-flexibility design pass -- exactly 2 pre-existing call sites existed, `write_comparison_csv` and `compute_retention`; `write_pairwise_csv` was not one of them). This checkpoint closes that gap for both `chemistry_basis` and the new `feature_policy_id` at once, rather than leaving the pre-existing `chemistry_basis` gap unaddressed while only adding a new check for `feature_policy_id`.
- **Evidence class:** ARCHITECTURAL DECISION (an all-vs-all matrix has no single reference to anchor a query-vs-reference gate against, unlike comparison/retention -- a homogeneity check over the whole collection is the correct generalization) + SYNTHETIC TEST (mixed-chemistry-basis rejection, mixed-feature-policy rejection, homogeneous-collection success, all asserting no output file is written on rejection).

### EV-POLICY-015 -- Closed-universe (interaction types) vs. open-universe (residues) canonicalization asymmetry
- **Category:** POLICY / ARCH
- **Claim:** `FeaturePolicy` fully collapses interaction-type include/exclude to one canonical effective set (EV-POLICY-004), but deliberately does **not** do the same for residues: there is no fixed "all possible residues" to resolve an exclude-list against ahead of time (the actual residues in any dataset are receptor/compound-dependent and unknowable at policy-construction time), so `residue_mode` (`"include"`/`"exclude"`) is retained explicitly as part of the policy's identity. An include-mode and an exclude-mode policy naming the same residues are never treated as equivalent.
- **Evidence class:** ARCHITECTURAL DECISION (design rationale settled during the frozen-contract design pass that preceded implementation -- a documented, deliberate asymmetry, not an inconsistency).

## 15. Required-Feature Screening Evidence (EV-REQ-*)

Required-feature screening (v1: exact-feature only), implemented as a
separate, additive checkpoint following the required-feature-screening
design audit. Distinguishes two, deliberately different questions:
FeaturePolicy answers "which interactions are included in this
fingerprint at all?" (§14); `FeatureRequirement` answers "which of
those interactions must a query fingerprint *retain* to satisfy a
screening qualification?" -- a pure post-hoc judgment over an
already-built fingerprint, never a change to `.features`,
`jaccard_similarity`, or `RetentionComparison`.

**`required_feature_pass` is never a biological, pharmacological, or
"hit" claim.** It states only whether a specific, user-named,
PLIP-derived interaction pattern was retained by one compound/pose's
fingerprint -- a syntactic/geometric fact, not an activity prediction.

### EV-REQ-001 -- `FeatureRequirement` self-validating structural invariants
- **Category:** REQ
- **Claim:** `FeatureRequirement.__post_init__` rejects, unconditionally: an empty `features` set, any malformed canonical feature string (reusing `parse_feature_key`'s existing validation), and any `mode` other than `"all"`/`"any"`.
- **Evidence class:** SYNTHETIC TEST (`tests/unit/test_feature_requirement.py`, 5 direct construction tests).

### EV-REQ-002 -- Canonical `requirement_policy` grammar determinism
- **Category:** REQ
- **Claim:** `requirement_policy_string` is `"features=<sorted,comma-joined>;mode=<all|any>"`, independent of construction-argument order.
- **Evidence class:** SYNTHETIC TEST.

### EV-REQ-003 -- `requirement_policy_id` deterministic SHA-256 derivation
- **Category:** REQ / DET
- **Claim:** `requirement_policy_id` is `"req_"` + the first 12 hex characters of `sha256(requirement_policy_string)` -- same algorithm as `FeaturePolicy.policy_id` (§14), but a distinct `req_` prefix so the two provenance namespaces are never visually confusable in a CSV.
- **Evidence class:** VERIFIED BY SOURCE INSPECTION (`retention.py::FeatureRequirement.requirement_policy_id`) + SYNTHETIC TEST (two independently constructed, identical requirements produce identical IDs; prefix/length asserted).

### EV-REQ-004 -- ALL/ANY exact-feature math
- **Category:** REQ
- **Claim:** `evaluate_requirement` computes `matched = R ∩ Q`, `missing = R - Q`, `required_feature_fraction = |matched| / |R|`; `"all"` mode passes iff `missing` is empty; `"any"` mode passes iff `matched` is non-empty.
- **Evidence class:** SYNTHETIC TEST (all-matched/partial-matched/none-matched for ALL mode; one-matched/multiple-matched/none-matched for ANY mode -- 6 tests total).

### EV-REQ-005 -- Empty/inactive requirement semantics
- **Category:** REQ
- **Claim:** "No requirement configured" is represented by `Optional[FeatureRequirement] = None`, never an empty-but-present `FeatureRequirement` (rejected at construction, EV-REQ-001). `evaluate_requirement(query, None)` returns `None`; `write_screening_csv`/`write_retention_detail_csv` render all seven/two requirement-derived columns as blank cells in that case -- the same not-applicable convention already used for retention fractions.
- **Evidence class:** SYNTHETIC TEST (`evaluate_requirement` returns `None`; a real CSV round-trip confirms every requirement-derived cell is blank).

### EV-REQ-006 -- `validate_requirement_within_policy` hard-reject
- **Category:** REQ / ARCH
- **Claim:** A required feature whose interaction type is excluded by the active `FeaturePolicy`, or whose residue is excluded (residue-exclude mode) or not in the residue-include allow-set, is rejected with `FingerprintDatasetError` at configuration-construction time -- before `preflight_outputs`, before any file is touched. A satisfiable required feature is accepted; `None` is never rejected by any policy.
- **Evidence class:** SYNTHETIC TEST (4 direct tests: type-excluded, residue-excluded, residue-not-included, satisfiable-accepted) + VERIFIED EMPIRICALLY (a real `FingerprintConfig` construction with an unsatisfiable requirement raises before any output file exists, confirmed live and by test).

### EV-REQ-007 -- `warn_if_requirement_absent_from_reference`
- **Category:** REQ
- **Claim:** A required feature absent from the reference fingerprint's own `.features` (including a genuinely `zero_interactions` reference) logs a warning and does **not** raise -- deliberately different from EV-REQ-006's hard rejection, since this case is merely unusual (a query could still gain the contact), not a mathematical impossibility.
- **Evidence class:** SYNTHETIC TEST (absent-from-reference warns; present-in-reference does not warn; zero-interactions reference warns; `None` requirement never warns -- 4 tests, using `caplog`) + VERIFIED EMPIRICALLY (a real `screen`/`fingerprint` run against the real CID 3152 fixture with a requirement naming a feature the reference genuinely lacks logs the expected warning and completes successfully, confirmed live).

### EV-REQ-008 -- Pose-level independent evaluation
- **Category:** REQ
- **Claim:** Two poses of the same identifier, with deliberately different feature sets, receive independently correct `required_feature_pass` values in `screening.csv` -- no compound-level aggregation exists or is introduced.
- **Evidence class:** SYNTHETIC TEST.

### EV-REQ-009 -- `screening.csv`/`retention_detail.csv` schema and provenance
- **Category:** REQ / PROV
- **Claim:** `screening.csv` gains `requirement_policy_id`, `requirement_policy`, `required_feature_count`, `matched_required_feature_count`, `missing_required_feature_count`, `required_feature_fraction`, `required_feature_pass` (additive, appended after the existing `feature_policy`/`feature_policy` columns). `retention_detail.csv` gains `requirement_policy_id`, `requirement_policy`, `matched_required_features`, `missing_required_features` (semicolon-delimited, sorted, same convention as `shared_features`). No separate requirement-detail CSV was introduced. `comparison.csv`/`matrix.csv`/`pairwise.csv` are unaffected -- requirement evaluation is confined to the retention-oriented outputs.
- **Evidence class:** SYNTHETIC TEST (direct CSV round-trip assertions for both files, active and inactive).

### EV-REQ-010 -- CID 3152 real-PLIP requirement evaluation
- **Category:** REQ
- **Claim:** Against the real, established CID 3152 fingerprint (12 rows: 1 hydrogen_bond / 9 hydrophobic / 2 pi_stacking): a requirement built from its own established features (`A:PHE295:hydrogen_bond`, `A:TRP286:pi_stacking`, `A:TRP86:pi_stacking`), ALL mode, correctly passes. A requirement naming a feature CID 3152 genuinely lacks (`A:PHE100:salt_bridge` -- zero real salt-bridge interactions exist for this compound), ALL mode, correctly fails. A mixed present/absent requirement, ANY mode, correctly passes.
- **Evidence class:** VERIFIED EMPIRICALLY (real PLIP throughout, `tests/regression/test_plip_regression.py`, committed CID 3152 fixture).
- **Explicit limitation (see EV-LIMIT-021):** this uses a **single real compound/pose**. It demonstrates the evaluation mechanism computes the expected ALL/ANY result correctly against one real, established fingerprint -- it does **not** demonstrate pass/fail differentiation across genuinely different real compounds. That would require a multi-compound real-library benchmark, which does not exist. Do not cite this evidence as validating requirement-based discrimination across a real screening library.

### EV-REQ-011 -- `fingerprint`/`screen` requirement-policy equivalence
- **Category:** REQ
- **Claim:** Given an identical `FeatureRequirement`, standalone `fingerprint` and `screen` (which internally delegates to the same `FingerprintEngine`/`build_fingerprints()`/writer path) produce byte-identical `requirement_policy`/`requirement_policy_id`/`required_feature_pass` for CID 3152.
- **Evidence class:** VERIFIED EMPIRICALLY (real CID 3152 fixture, real `ScreenEngine`/`FingerprintEngine` runs, `tests/integration/test_feature_policy_orchestration.py`).

### EV-REQ-012 -- Requirement-active determinism after interaction-row shuffle
- **Category:** REQ / DET
- **Claim:** Under an active required-feature policy, `fingerprints.csv`/`screening.csv`/`retention_detail.csv` are byte-identical regardless of `interactions.csv` row order.
- **Evidence class:** VERIFIED EMPIRICALLY (real CID 3152 fixture, `tests/regression/test_determinism.py`, extending the existing shuffle-determinism tests).

### EV-REQ-013 -- Output-safety / failure-atomicity integration point
- **Category:** REQ / SAFE
- **Claim:** The hard-reject case (EV-REQ-006) fires inside `FingerprintConfig`/`ScreenConfig.__post_init__`, strictly before `preflight_outputs()`/`check_output_collisions()` are ever reached -- i.e. before any engine's `run()` method is even called. This does not weaken the existing preflight guarantee; it runs strictly earlier than it.
- **Evidence class:** SYNTHETIC TEST (constructing an unsatisfiable-requirement config raises, and no output file exists afterward) + ARCHITECTURAL DECISION (validation-timing rationale).

### EV-REQ-014 -- No comparison-compatibility gate needed for requirements
- **Category:** REQ / ARCH
- **Claim:** Unlike `feature_policy_id` (persisted per-`InteractionFingerprint` state, needing `require_matching_feature_policy`), a required-feature policy is a single, run-level parameter applied uniformly by the CSV writer at write time -- it is never stored on `InteractionFingerprint` itself. There is no scenario where two already-built fingerprints could "disagree" about which requirement applies, so no `require_matching_feature_requirement()`-style gate exists or is needed.
- **Evidence class:** ARCHITECTURAL DECISION (design rationale from the audit, confirmed by the implementation: `InteractionFingerprint`'s schema is unchanged by this checkpoint).

### EV-REQ-015 -- `required_feature_pass` boolean CSV rendering
- **Category:** REQ / PROV
- **Claim:** `required_feature_pass` is written as the raw Python `bool` value through `csv.DictWriter`, rendering as the literal strings `"True"`/`"False"` -- confirmed, before implementation, to be the exact same convention `docking_scores.csv`'s existing `selected` (bool) column already uses (verified by direct source inspection of `score_selection.py::write_score_audit_csv` and by an isolated `csv.DictWriter` reproduction).
- **Evidence class:** VERIFIED BY SOURCE INSPECTION + VERIFIED EMPIRICALLY (live CLI run confirmed `required_feature_pass = True`/`False` literal strings in a real `screening.csv`).

## 16. Compound Identity Evidence (EV-IDENT-*)

Dataset-native compound-identity normalization and docking-output ↔
reference-ligand matching, implemented as a focused checkpoint
following the identity-matching implementation directive.

**Architectural decision, stated explicitly:** a Dock2MD compound
identifier is an arbitrary string, dataset-native to whatever docking
library is supplied -- never required to be numeric, never coerced to
`int`, and not inherently a PubChem CID. PubChem CID resolution
(`resolve_identifier_as_cid`/`extract_explicit_cid`,
`--fetch-pubchem`/`--identifier-source pubchem`) remains a separate,
optional, explicit-opt-in mechanism, entirely unmodified by this
checkpoint. This checkpoint is strictly **identity/file-matching**
evidence -- it does not itself validate, and must never be cited as
validating, any PLIP/chemistry result. (PDBQT reference-ligand
chemistry reconstruction did not exist at the time this section was
written; it was implemented and validated in a later checkpoint --
see §17's EV-CHEM-* entries.)

### EV-IDENT-001 -- `CompoundIdentity` docking/reference normalization rules
- **Category:** IDENT
- **Claim:** `CompoundIdentity.from_docking_filename` strips exactly one recognized, anchored docking-output suffix (`_out`, `_docked`, `_dock`, `_vina`) from the end of a filename's stem, after first checking (and reusing, never reimplementing) `IdentifierResolver`'s existing CHEMBL/ZINC/CID-prefix detection. `CompoundIdentity.from_reference_filename` never strips a docking-output suffix -- the complete stem (after the same prefix check) is always the identity. Case is preserved throughout.
- **Evidence class:** SYNTHETIC TEST (`tests/unit/test_compound_identity.py` -- real-style `rank_1_Mol_0` pair, ZINC/CHEMBL/alphabetic/underscore-rich/leading-zero identifier shapes, anchored-suffix and unknown-suffix-preservation cases, reference-stem-never-suffix-stripped case).

### EV-IDENT-002 -- Real-style docking ↔ reference matching via `DirectoryMatcher`
- **Category:** IDENT
- **Claim:** `DirectoryMatcher` (now indexing `.sdf`/`.mol2`/`.pdbqt` reference candidates, previously `.sdf`/`.mol2` only) correctly pairs `rank_1_Mol_0_out.pdbqt` ↔ `rank_1_Mol_0.pdbqt`, `ZINC000123_out.pdbqt` ↔ `ZINC000123.sdf`, `CHEMBL25_docked.pdbqt` ↔ `CHEMBL25.mol2`, `ligand_A_dock.pdbqt` ↔ `ligand_A.pdbqt`, `Mol_0042_vina.pdbqt` ↔ `Mol_0042.sdf`.
- **Evidence class:** SYNTHETIC TEST (`tmp_path`-based, real `DirectoryMatcher.find()` calls, no chemistry parsing involved).

### EV-IDENT-003 -- Ambiguous reference-match rejection
- **Category:** IDENT / SAFE
- **Claim:** Two reference-ligand candidates normalizing to the same identity (`compound.sdf` + `compound.mol2`; `rank_1_Mol_0.pdbqt` + `rank_1_Mol_0.sdf`) raise `AmbiguousLigandMatchError` rather than being silently resolved via an implicit format priority -- unless exactly one candidate's own raw stem matches the docking file's raw stem exactly, in which case that is not ambiguous.
- **Evidence class:** SYNTHETIC TEST (3 cases: SDF-vs-MOL2 ambiguity, PDBQT-vs-SDF ambiguity, and the exact-stem-match disambiguation case, the last using a real CID-prefix collision scenario to exercise the tie-break meaningfully).

### EV-IDENT-004 -- Duplicate normalized docking-identity rejection
- **Category:** IDENT / SAFE
- **Claim:** `check_no_duplicate_docking_identities` raises `DuplicateCompoundIdentityError` when two distinct docking files normalize to the same identity (`compound_out.pdbqt` + `compound_docked.pdbqt`; `rank_1_Mol_0_out.pdbqt` + `rank_1_Mol_0_docked.pdbqt`), and does not raise for genuinely distinct identities. Wired into `InteractionsEngine._run_batch`/`_run_with_score_selection` and `parser.py`'s `BatchLoader.jobs()`, run once against the full discovered file list before any per-file processing begins.
- **Evidence class:** SYNTHETIC TEST.

### EV-IDENT-005 -- Existing CID/CHEMBL/ZINC behavior unchanged
- **Category:** IDENT / PROV
- **Claim:** `CompoundIdentity`'s prefix check reuses `IdentifierResolver._DATABASE_PREFIX` directly (never reimplemented), so every existing CID/CHEMBL/ZINC-style filename (including the real `cid3152_docking.pdbqt`/`CID3152.pdbqt`/`3152.pdbqt` fixture forms) resolves identically to its prior, already-established behavior. `IdentifierResolver.resolve()` itself, `resolve_identifier_as_cid`, and `extract_explicit_cid` are entirely untouched by this checkpoint.
- **Evidence class:** VERIFIED BY SOURCE INSPECTION (no changes to `IdentifierResolver.resolve`/`pubchem_client.py`) + SYNTHETIC TEST + VERIFIED EMPIRICALLY (full 283-test suite, including every prior PubChem-offline/CID-3152 regression, remains green).

### EV-IDENT-006 -- Generic identifiers never heuristically treated as PubChem CID
- **Category:** IDENT / PROV
- **Claim:** `resolve_identifier_as_cid` returns `None` for `rank_1_Mol_0`, `ligand_A`, `Mol_0042`, `cid_3152` -- none of `CompoundIdentity`'s dataset-native output is ever numeric-coerced or sent to PubChem.
- **Evidence class:** SYNTHETIC TEST.

### EV-IDENT-007 -- Deterministic ordering remains lexical, not natural/numeric
- **Category:** IDENT / DET
- **Claim:** `score_selection.py`'s existing `(score, identifier, pose)` tie-break is confirmed, with a realistic multi-token example, to remain plain lexical string comparison -- `"rank_10_Mol_5"` sorts before `"rank_2_Mol_1"` (`'1' < '2'` as the first differing character), the opposite of natural/numeric sort order. No natural-sorting was introduced.
- **Evidence class:** SYNTHETIC TEST (`tests/unit/test_score_selection.py`).

### EV-IDENT-008 -- Real end-to-end pipeline with a dataset-native identifier
- **Category:** IDENT
- **Claim:** The real, committed CID 3152 fixture, copied under dataset-native filenames (`rank_1_Mol_0_out.pdbqt` / `rank_1_Mol_0.sdf`), produces `identifier == "rank_1_Mol_0"` throughout `interactions.csv`, `interactions.summary.csv`, `fingerprints.csv`, and `screen`'s `screening.csv` -- with the established 12-row/8-feature CID 3152 baseline itself completely unchanged (this is identity/orchestration coverage, not a new chemistry result).
- **Evidence class:** VERIFIED EMPIRICALLY (real PLIP throughout, `tests/integration/test_compound_identity_orchestration.py`).

### EV-IDENT-009 -- Real dataset matching preflight (read-only)
- **Category:** IDENT
- **Claim:** Against the real, local 1,735-compound docking library (`docking_results/` ↔ `Ligands/`): 1,735 docking files, 1,735 reference-ligand files, 1,735 unique normalized identities on each side, 0 duplicate normalized identities on either side, 1,557 exact matched pairs, 178 unmatched docking files, 178 unmatched reference-ligand files (by identity -- not the same 178 identities on each side), 0 ambiguous matches.
- **Evidence class:** VERIFIED EMPIRICALLY, but strictly as **identity/file-matching evidence only** at the time it was gathered -- read-only, no `BuildEngine`, no reconstruction, no PLIP, no ligand conversion, no PubChem query. PDBQT reference-ligand chemistry reconstruction was implemented in a later checkpoint (see EV-CHEM-* in §17) and empirically validated against every one of these 1,557 matched compounds' embedded-SMILES metadata (EV-CHEM-002) plus a real end-to-end reconstruction/PLIP run on one of them (EV-CHEM-005) -- this entry itself remains purely identity-matching evidence and should not be read as a chemistry claim on its own.

## 17. PDBQT Embedded-SMILES Chemistry Evidence (EV-CHEM-*)

Solves the limitation recorded in EV-LIMIT-022: a `.pdbqt` reference
ligand carrying an embedded `REMARK SMILES` annotation (the format
ligand-preparation tools such as Meeko write) can now proceed through
full chemistry-aware reconstruction and PLIP analysis, with an
explicit, distinct `chemistry_basis=pdbqt_embedded_smiles` provenance
value. A `.pdbqt` reference **without** that annotation is still
rejected outright (EV-LIMIT-023) -- there is no geometry-based
fallback.

### EV-CHEM-001 -- Embedded SMILES chosen over geometry-based bond-order inference
- **Category:** CHEM / ARCH
- **Claim:** RDKit-parsed embedded `REMARK SMILES` gives correct bond order, aromaticity, and formal charge by construction (deterministic SMILES perception), whereas blind geometry-based inference (`rdDetermineBonds` on the real, committed CID 3152 fixture, evaluated in a separate prior audit) recovered 0/12 aromatic atoms, got ~42% of bond orders wrong, and contradicted the known formal charge. The embedded-SMILES path is the scientifically preferable chemistry source for `.pdbqt` reference files that carry it.
- **Evidence class:** ARCHITECTURAL DECISION, informed by a prior VERIFIED EMPIRICALLY comparison.

### EV-CHEM-002 -- `REMARK SMILES IDX` gives a complete, verified atom correspondence (real dataset)
- **Category:** CHEM
- **Claim:** Across all 1,557 real, identity-matched compounds in the local 1,735-file docking library (`docking_results/` ↔ `Ligands/`): 0 missing `REMARK SMILES` lines, 0 RDKit SMILES-parse failures, 0 heavy-atom-count mismatches between the parsed SMILES and the file's own heavy atoms, 0 `SMILES IDX` coverage gaps. Re-verified with explicit, separate checks (not merely inferred from matching set sizes): the `SMILES IDX` mapping is unique on the SMILES-index side (1,557/1,557), unique on the PDBQT-serial side (1,557/1,557), and forms a true bijection onto both the parsed SMILES's atom indices and the file's own heavy-atom serials (1,557/1,557) -- a complete, gap-free, verified one-to-one correspondence in every case, not merely equal-sized sets. 4 of the 1,557 compounds carry a non-zero formal charge, correctly captured.
- **Evidence class:** VERIFIED EMPIRICALLY (real dataset, read-only survey -- no PLIP, no reconstruction, no file modification).

### EV-CHEM-003 -- `REMARK H PARENT` semantics found ambiguous; deliberately not used
- **Category:** CHEM / ARCH
- **Claim:** For a real multi-hydrogen reference ligand (`rank_1_Mol_0.pdbqt`, 3 explicit polar hydrogens), the simplest sequential-pair reading of `REMARK H PARENT` disagreed with the file's own heavy-atom identity for one of the three pairs -- its exact semantics could not be established with confidence from the examples available. All hydrogens (including the file's own explicit ones) are instead regenerated via RDKit's `AddHs(addCoords=True)` and refined by the existing, unmodified heavy-atom-fixed `HydrogenOptimizer`, sidestepping the ambiguity entirely rather than guessing.
- **Evidence class:** PRELIMINARY OBSERVATION (a single real multi-hydrogen compound), informing an ARCHITECTURAL DECISION.

### EV-CHEM-004 -- Docking-pose / reference atom-count compatibility (real dataset)
- **Category:** CHEM
- **Claim:** Across all 1,557 real identity-matched compounds, each docking-pose file's per-pose atom count matches its reference file's own total atom count exactly (0 mismatches) -- confirming `AtomMapper`'s existing positional-fallback strategy (unmodified) is generally usable across this dataset without new atom-mapping logic.
- **Evidence class:** VERIFIED EMPIRICALLY (read-only survey).

### EV-CHEM-005 -- Real end-to-end reconstruction and PLIP analysis (real compound, real receptor)
- **Category:** CHEM
- **Claim:** `rank_1_Mol_0` (real compound, real `receptor_clean.pdbqt` receptor) reconstructs and analyzes successfully end-to-end through the new path: `AtomMapper` correctly falls back to positional matching (generic, ambiguous atom names, as expected for this file convention), `CoordinateTransfer` preserves the docking pose's own heavy-atom coordinates exactly (verified byte-for-byte against the source PDBQT file), PLIP produces 16 real interactions (3 hydrogen bonds: GLN47/THR63/ALA55; 11 hydrophobic contacts; 2 salt bridges: HIS56/ARG136) against biologically plausible active-site residues consistent with previously-established real DHODH active-site residues, and `chemistry_basis=pdbqt_embedded_smiles` is recorded correctly.
- **Evidence class:** VERIFIED EMPIRICALLY (real PLIP, real receptor, real compound; ad hoc verification -- see EV-CHEM-006 for the committed, repeatable regression coverage).

### EV-CHEM-006 -- Committed regression coverage
- **Category:** CHEM
- **Claim:** `tests/unit/test_pdbqt_reference_ligand.py` (12 tests) and `tests/integration/test_pdbqt_reference_orchestration.py` (3 tests) cover: successful parsing via embedded SMILES, exact heavy-atom coordinate preservation, correct (non-inferred) bond orders, hydrogen regeneration with non-degenerate placement, 6 distinct malformed-metadata rejection cases (missing SMILES, unparseable SMILES, missing IDX, IDX atom-count mismatch, IDX serial gap, and a non-bijective IDX mapping where two distinct PDBQT serials claim the same SMILES index), correct `chemistry_basis=pdbqt_embedded_smiles` provenance through a real reconstruction/PLIP run (a small, programmatically-generated synthetic ligand against the real, committed CID 3152 receptor fixture), exact docking-pose heavy-atom coordinate preservation through the full pipeline, and confirmation that the pre-existing SDF path's `chemistry_basis=reference_chemistry` is unchanged.
- **Evidence class:** SYNTHETIC TEST + VERIFIED EMPIRICALLY (real PLIP in the integration tests).

### EV-CHEM-007 -- FeaturePolicy / required-feature screening compatibility
- **Category:** CHEM / POLICY / REQ
- **Claim:** A real `screen` run on `rank_1_Mol_0` with a required feature (`A:GLN47:hydrogen_bond`, ALL mode), using itself as its own reference, produces `jaccard_similarity=1.0`, `required_feature_pass=True`, and a valid `feature_policy_id` -- confirming FeaturePolicy and required-feature screening behave identically regardless of whether the underlying chemistry came from SDF/MOL2 or PDBQT-embedded-SMILES (neither mechanism inspects `chemistry_basis`).
- **Evidence class:** VERIFIED EMPIRICALLY (real PLIP, real receptor/compound; ad hoc verification, not a committed automated test).

### EV-CHEM-008 -- Zero regression on all prior baselines
- **Category:** CHEM / PROV
- **Claim:** CID 3152 reconstruction MD5 (`06d664fda4e5bff6f460f9278430237e`), PLIP regression (12-row breakdown), 8-feature fingerprint, all FeaturePolicy and required-feature-screening regression tests, and the complete pre-existing 283-test baseline all remain passing, unchanged. The full suite (298 tests, +15 new -- including one added specifically to make the `SMILES IDX` non-bijection rejection case explicit) passes with 0 failures.
- **Evidence class:** VERIFIED EMPIRICALLY.

## 19. Architecture-Hardening Evidence (EV-HARDEN-*)

Follows the first real mid-large-library interaction-fingerprint
benchmark (DHODH, top-20% of a real 1,735-compound docking library,
commit `6386068`). Establishes stable, reusable workflow-stage
boundaries (DISCOVER → MATCH/RESOLVE → ELIGIBILITY → SELECT → PROCESS
→ ANALYZE → EXPORT) and fixes/generalizes the two genuine defects that
benchmark exposed. This section is architecture/mechanism evidence --
it does not add to, or reinterpret, any DHODH biological claim (there
is none in this ledger; see §17's own scope note).

### EV-HARDEN-001 -- PDBQT atom-type column-parsing bug: root cause and fix
- **Category:** HARDEN / ARCH
- **Claim:** Root cause confirmed by direct inspection: AutoDock's partial-charge field has no fixed width (a negative charge is one character wider than a positive one, with no compensating padding in real files), shifting the following column left by one and truncating a genuine two-letter element symbol (`Cl` confirmed real; `Br`/`Na`/`Mg`/`Ca`/`Fe`/`Zn`/`Mn` structurally at identical risk) to its first letter -- harmless only for AutoDock's two-letter H-bond-role suffix codes (`OA`/`NA`/`SA`/`HD`/`HS`), whose first character already is the correct element. Fixed via one shared last-whitespace-token extraction function (`_extract_pdbqt_atom_type`), applied at all 3 genuinely-PDBQT-format atom-parsing sites (`ProteinParser._parse_pdbqt`, `LigandParser._parse_pdbqt_reference`, `DockingPoseParser._parse_pose`) -- deliberately NOT applied to the two genuinely-different-format PDB parsers (`ProteinParser._parse_pdb`, `ComplexLigandParser`), which don't share this variable-width-charge-field convention.
- **Evidence class:** SYNTHETIC TEST (20 tests, including real negative-charge-formatted fixtures for `Cl`/`Br`/`Na`/`OA`/`NA`/`HD`) + VERIFIED EMPIRICALLY (real, private 1,735-compound dataset: all 18 previously-failed compounds recovered, 18/18; a full corrected re-run selected 312/312 successfully, matching the intended top-20% exactly).

### EV-HARDEN-002 -- Pre-existing, unrelated non-determinism discovered incidentally
- **Category:** HARDEN / LIMIT
- **Claim:** One real compound (identifier withheld -- private dataset) showed run-to-run interaction-count variability (20-22 interactions across 5 repeated runs of the byte-identical input) on the already-fixed code -- confirmed unrelated to EV-HARDEN-001's fix (reproduced identically regardless of it). Root cause not investigated in this checkpoint (out of scope; likely floating-point-order sensitivity in MMFF hydrogen optimization or PLIP's own geometric thresholding for a borderline contact).
- **Evidence class:** PRELIMINARY OBSERVATION (single real compound, 5 runs) -- not a validated benchmark of this behavior's prevalence.

### EV-HARDEN-003 -- Candidate-eligibility stage makes the top-percent/top-N denominator correct
- **Category:** HARDEN / ARCH
- **Claim:** New `resolve_candidate_eligibility` (`candidate_eligibility.py`), wired into `InteractionsEngine._run_with_score_selection` immediately before `select_records`, decides once per compound identity (never per pose) whether a reference ligand, explicit ligand, or resolvable PubChem CID (filename-only, no network call) exists -- ineligible candidates are excluded from the ranked population and recorded as a controlled `stage="eligibility"` failure, never silently consuming top-percent/top-N quota. Confirmed on the real 1,735-file benchmark dataset: pointing `interactions --top-percent 20` directly at the raw `docking_results/`/`Ligands/` directories now reproduces the exact corrected selection (312 of the 1,557 chemistry-eligible compounds) with no custom manifest-building script -- previously required one.
- **Evidence class:** SYNTHETIC TEST (9 tests) + VERIFIED EMPIRICALLY (real dataset, real reconstruction/PLIP).

### EV-HARDEN-004 -- Fixed/frozen feature-schema mode
- **Category:** HARDEN / ARCH
- **Claim:** New `FeatureSchema` (observed/fixed modes, deterministic `schema_id` depending only on the feature set, never construction order), `feature_schema.csv` I/O, and `write_matrix_csv`'s optional `schema` parameter confirmed to: zero-fill schema features absent from a given dataset (never omitted); exclude -- and separately report, never silently add -- dataset-observed features outside a supplied fixed schema; produce a byte-identical matrix when a schema derived from one dataset is re-applied to the same dataset; hard-reject a schema containing a feature outside the active `FeaturePolicy`'s allowed universe (`validate_schema_within_policy`, mirroring `validate_requirement_within_policy`'s existing pattern). **Strengthened** with a genuine two-dataset integration test (dataset A derives/saves a schema; a genuinely different dataset B -- missing one of A's schema features, and observing one feature outside A's schema -- reuses it unmodified): confirmed identical column names/order, the absent feature zero-filled, the outside-schema feature excluded (not silently added) and reported, `schema_id` unchanged, and the resulting matrix deterministic across repeated exports.
- **Evidence class:** SYNTHETIC TEST (16 tests, including the two-dataset integration test) + VERIFIED EMPIRICALLY (real CID 3152 dataset round-trip).

### EV-HARDEN-005 -- Generic fingerprint analysis closes a real, demonstrated package gap
- **Category:** HARDEN / ARCH
- **Claim:** `fingerprint_analysis.py` (feature-count distribution; canonical-feature, residue-engagement, and interaction-type prevalence; configurable prevalence bands; pairwise Jaccard summary computable without writing the O(n²) dense `pairwise.csv`; most/least-similar pair ranking) replaces the exact two ad hoc, throwaway scripts (~250 combined lines) the real DHODH benchmark needed because Dock2MD could generate fingerprints but not describe them. Contains zero residue names, zero biological interpretation, and zero study-specific combination logic by construction -- every test uses synthetic, non-DHODH residue labels.
- **Evidence class:** SYNTHETIC TEST (8 tests).

### EV-HARDEN-006 -- Structured run manifest and stage timing
- **Category:** HARDEN / ARCH
- **Claim:** `RunManifest`/`StageTimer` (`run_manifest.py`) confirmed end-to-end on real `InteractionsEngine`/`FingerprintEngine`/`ScreenEngine` runs (real PLIP, real reconstruction): every field is either copied from a count the engine already computed or a `time.perf_counter()` duration actually measured -- never an invented/estimated stage. Opt-in on all three commands (`--run-manifest`) -- no existing caller's output-file set changes unless requested. `ScreenEngine`'s composition strategy is corrected in EV-HARDEN-010 below (superseding the "dict-summing" description originally recorded here).
- **Evidence class:** SYNTHETIC TEST (6 tests) + VERIFIED EMPIRICALLY (real runs).

### EV-HARDEN-007 -- Stable internal requirement-expression abstraction (not yet CLI-wired)
- **Category:** HARDEN / ARCH
- **Claim:** `AllOf`/`AnyOf`/`ExactFeaturePredicate`/`ResidueEngagementPredicate` (`requirement_expression.py`) confirmed to correctly express all three rules the real benchmark's literature-driven candidates needed but the flat exact-feature ALL/ANY `FeatureRequirement` cannot: residue engagement regardless of interaction type; `A AND (B OR C)`; and an AND of two OR-groups (polar-anchor-engagement AND hydrophobic-tunnel-engagement). `compile_flat_requirement()` confirmed to reproduce today's exact `--require-features`/`--require-mode` ALL/ANY semantics exactly, proving today's contract is a strict subset of this model. Deliberately not wired into any CLI flag, config field, or production evaluation path this checkpoint -- see EV-LIMIT-025.
- **Evidence class:** SYNTHETIC TEST (12 tests).

### EV-HARDEN-008 -- pairwise.csv header hygiene fix
- **Category:** HARDEN
- **Claim:** The blank first header cell (read by pandas as `"Unnamed: 0"`) is now the explicit, stable `"identifier"` label. Matrix symmetry, diagonal `1.0`, deterministic `(identifier, pose)` ordering, and exact Jaccard semantics all confirmed unchanged -- the two existing tests asserting the old blank-header value were updated to assert the new one (not weakened; the assertion's substance -- symmetry/diagonal/ordering -- is untouched).
- **Evidence class:** SYNTHETIC TEST.

### EV-HARDEN-009 -- Run-manifest funnel counts use explicit compound-vs-pose units, never mixed
- **Category:** HARDEN / ARCH
- **Claim:** A first version of the run manifest reported `discovered_candidate_count` (file/identity-level: 1,735) alongside `eligible_count`/`ineligible_count`/`selected_count` computed from pose-level records (13,244/1,530/312) under generic, unit-less names -- comparing counts from different population units under one name. Corrected: `FunnelCounts` (`run_manifest.py`) now separates every count into an explicit `*_compound_count` (distinct compound identities) or `*_pose_count` (individual (identifier, pose) records) field. Re-verified on the real benchmark dataset: `discovered_compound_count=1735`, `eligible_compound_count=1557`, `ineligible_compound_count=178` (`1557+178=1735`, exact), `selected_compound_count=312`, `rejected_compound_count=1245` (`312+1245=1557`, exact -- deliberately excluding the structural `rejected_nonbest_compound_pose` reason, a byproduct of compound-mode selection's one-representative-pose-per-compound rule, not a genuine ranking rejection), `reconstruction_success_count=312`, `plip_success_count=312`, and (via the separate `fingerprint` stage) `fingerprint_count=312` -- reproducing the intended identity-level funnel `1735 -> 1557 -> 312 -> 312 -> 312 -> 312` exactly, with pose-level counts (`eligible_pose_count=13244`, etc.) reported separately and never conflated with the identity-level ones.
- **Evidence class:** SYNTHETIC TEST (5 new/updated tests) + VERIFIED EMPIRICALLY (real 1,735-compound dataset).

### EV-HARDEN-010 -- Screen manifest composed semantically, never by summing shared lifecycle counts
- **Category:** HARDEN / ARCH
- **Claim:** The original `screen` manifest composition (`RunManifest.merge`) dict-summed every shared numeric field between the interactions-stage and fingerprint-stage sub-manifests -- for lifecycle/funnel counts (e.g. a hypothetical shared `selected_count`), this would double-count entities both sub-engines observed, rather than combining genuinely disjoint information. Corrected: `combine_screen_manifest` (`run_manifest.py`) takes the interactions sub-manifest's `funnel` as-is (the only stage that observes discover/eligibility/selection/reconstruction/PLIP) and copies in only `fingerprint_count` from the fingerprint sub-manifest (a field the interactions sub-manifest never sets, so there is nothing to double-count); each sub-engine's own stage-specific detail (`interactions_stage`/`fingerprint_stage`, including their own separate `stage_timings_seconds`) is carried through unmodified in its own namespace, never flattened together. Confirmed on a real `screen` run (real PLIP): the combined manifest's `funnel.fingerprint_count` equals the fingerprint stage's own row count exactly, with no field summed across stages.
- **Evidence class:** SYNTHETIC TEST (5 tests, including an explicit non-double-counting assertion where `fingerprint_count` deliberately differs from `selected_compound_count`) + VERIFIED EMPIRICALLY (real `screen` run).

