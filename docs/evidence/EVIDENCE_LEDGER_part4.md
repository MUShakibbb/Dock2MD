## 26. Potential Manuscript Evidence Map

**Not manuscript prose -- an index only.**

**Wording standing note (2026-10-31): read every "pre-registered" in this ledger as "pre-specified".** "Pre-registered" needs a public, timestamped record made before the data. The repository is private, so no such record exists for any study here (UOX, Validation F, Validation G, Validation D). Each design was fixed in a version-controlled file before its data, on the local commit record, which is not independently timestamped (`EV-BENCH-230`, correction of 2026-09-27). The historical entries keep the older word as the record of what was written; manuscript text must say "pre-specified", and may say "pre-registered" only for a study whose design was made public before its data.

### Methods
- Reconstruction workflow: EV-REC-001–004, EV-REC-101–103
- PubChem resolution: EV-PUBCHEM-001–005
- PLIP normalization: EV-PLIP-001–005
- Fingerprint construction: EV-FP-001–003, EV-PLIP-002
- Retention metrics: EV-RET-001–003
- Docking-score preselection: EV-SCORE-001–008
- Provenance controls: EV-PROV-001–008, EV-ARCH-001–003
- Feature-policy filtering (interaction-type/residue selection): EV-POLICY-001–002, EV-POLICY-004–006, EV-POLICY-015
- Required-feature screening (exact-feature v1): EV-REQ-001–006, EV-REQ-014–015
- Dataset-native compound-identity normalization and matching: EV-IDENT-001–006
- PDBQT embedded-SMILES chemistry-aware reference-ligand reconstruction: EV-CHEM-001–004, EV-CHEM-006
- Candidate-eligibility stage, fixed/frozen feature schema, generic fingerprint analysis, run manifest/stage timing, requirement-expression abstraction: EV-HARDEN-001, EV-HARDEN-003–008
- Docking-engine adapter boundary, normalized score object, direction-aware selection: EV-ADAPT-001–005
- rDock/rxDock output adapter, generic score-schema migration, native-chemistry reconstruction, `--engine` CLI selection: EV-ADAPT-006–011
- Smina/GNINA output adapters, configurable GNINA primary score, raw-score audit provenance, `--gnina-score` CLI selection: EV-ADAPT-012–015
- `DockingUnit` container-backed-engine discovery/identity abstraction (no Glide adapter implemented this checkpoint): EV-ADAPT-016
- Glide output adapter: real semantics audit, `(title, atom_count, chemistry_signature)` identity grouping, native-Maestro-chemistry reconstruction, `container_backed` dispatch, `--engine glide` CLI selection: EV-ADAPT-017–020
- AutoDock4 output adapter: real self-generated `.dlg` audit, explicit run-vs-cluster pose semantics, `raw_scores` cluster/energy/Ki provenance, `--engine autodock4` CLI selection: EV-ADAPT-021
- Docking-execution input/preparation audit (pre-implementation, no `DockingRunner` code exists yet): ligand/receptor chemistry-loss boundaries, conversion-route safety, MMFF94/UFF force-field policy, tabular-SMILES-library input contract: EV-PREP-001–011
- MD subsystem architecture, parameterization ecosystems (GAFF2/ACPYPE, CGenFF/CHARMM36, OpenFF research-frozen), system preparation, execution-policy validation taxonomy, simulation orchestration, trajectory analysis, productization (CLI/YAML/resume/apo/solvation/templates/packaging), and the Quick MD CLI: EV-MD-001–018 (§24)
- Ranking-configuration vocabulary redesign (schema/parser, soft-eligibility `mode: penalize`, `hydrogen_bonds`/`binding_site_coverage` metrics, documentation/template migration): EV-RANK-008–011 (§23)

- Autobox geometry: exact real match of the `--box_enveloping` formula against Meeko, real per-engine execution re-verification (Vina/Smina/GNINA/AutoDock4/rDock), the rDock native `REF_MOL`/`RbtLigandSiteMapper` site mapper at symbol level, and `BoxProvenance` completeness: EV-BOX-001-005
- GNINA preparation/execution behaviour not empirically available -- recorded as a limitation rather than assumed: EV-PREP-012
- Ranking-layer design evidence: `CNN_VS` found insufficiently primary-sourced, `minimizedAffinity` units and lineage-consistent direct use from real output headers, master-YAML/ranking-layer reuse of existing architecture with zero duplicate logic, frozen DD-049 spec corrections, the master-workflow YAML + compound-ranking layer implemented and validated end-to-end, the normalized missing-metric aggregate with `--config` CLI override, and author-declared geometric bands materially changing ranking and selection on a real dataset: EV-RANK-001-007, EV-RANK-012
- Docking-execution end-to-end evidence: real Vina/Smina/AutoDock4/rDock runs through their runners with no new normalization code, `GninaRunner` command-construction unit coverage, the `RunEngine` streaming pipeline's absolute-threshold gate and per-candidate failure isolation, the `dock2md run` CLI subprocess end-to-end, DD-043 companion-chemistry pairing via the existing `AtomMapper`, MOL2 multi-record ingestion (a real silent-truncation defect found and fixed), and `--keep-complexes` (a real inert-flag defect found and fixed): EV-RUN-001-012 (the GNINA command-construction claim of EV-RUN-006 is superseded by EV-RUN-009)
- UOX chemistry-fidelity benchmark -- parameterization and construction findings: CGenFF silently neutralizing a correctly-declared anionic heteroaromatic, the failure being specific to the anion rather than the scaffold, CHARMM-GUI's structure preview being a re-embedded depiction rather than the input pose, CGenFF renaming ligand atoms and breaking name-based interaction mapping, the GAFF2/AM1-BCC sanity check on both arms, the neutron-deuterium stripping that discarded the observed histidine protonation (and the pdb2gmx His256 mis-assignment), the conventional arm's ligand reproducing exactly from the deposited structure but only under Open Babel 3.2.1, and the MD interaction analysis scoring foreign PLIP sites and losing chain identity: EV-UOX-001-008 (§27)
- Comparator fairness (why Validation F's Open Babel and RDKit arms were not fair baselines; the fair-comparator methods paragraph in `PUBLICATION_SCOPE.md` §3): EV-BENCH-216
### Results / Software validation
- Chemistry fidelity, Validation F Population B (N=600, both arms re-run at `e28a50b`; the paper's primary validation): EV-BENCH-222
- Reference-discrepancy registry (N=138; the pre-DD-242 silent builds and the post-DD-242 refusals are one result): EV-BENCH-228
- Validation G Stage 3, three arms from identical coordinates (N=120, final; report P_rank beside P_MD): EV-BENCH-230
- Validation G template-aware comparator (E = 108; equivalence with the RDKit template recipe; bounds how EV-BENCH-230's Arm 1 is read): EV-BENCH-231
- Validation G oracle re-score (V0/V1/V2; the 103-versus-49 gap is formal-charge disagreement, no heavy-atom difference detected; the pH 7.4 reading inverts S4): EV-BENCH-277
- Validation F Population C (472 fresh deposits, one frozen pass; 9 of 437 InChI flags in the primary stratum, all traced post hoc to the wwPDB descriptor; 6 of 6 stereoisomer deposits refused): EV-BENCH-279
- Validation A dataset located and re-verified (68,309 files, 0 mismatches over 21 targets); package commit recovered from the run manifests (`8dbc52c` = `4329631` source): EV-BENCH-280
- Validation G ACPYPE timeout supplement (48 of 49 timed-out arm-systems parameterise at 3600 s; headline contrast unchanged, comparator discordances shrink and stay non-significant, timeout caveat may drop for supplement-based sentences; no equivalence claimed): EV-BENCH-281
- Negative controls after the DD-456 metal gate merged (#475, `a8c2fd8`): 10 of 10 implemented controls refuse correctly with GROMACS on `PATH`; NEG-006 now refuses: EV-BENCH-282
- The one arm-system that still failed at 3600 s in the ACPYPE supplement (`208_9CY2_JD5_arm1`) parameterises in 1439 s when run alone starting at load 0.4; its recorded failure was load-confounded; separately labelled, the recorded result stands: EV-BENCH-283
- Number-trace pass over the manuscript's headline numbers at `3d77cf4` (135 recomputed checks agree); the Population B release window is 2023-01-01 to 2025-12-31 and its manifest hash is `72713b65...`, not as EV-BENCH-220 states; descriptive record of the five stored `validate-docking` reports: EV-BENCH-284
- Two real, externally supplied docking outputs read through the parsers: a 2.57 GB Glide `.maegz` chunk (490,243 poses, 468,110 identities, no scan failures; forward reads cheap, jumping back costs a full re-read) and a GOLD 5.3.0 ChemPLP folder (10 solutions from two overlapping runs, stereochemistry preserved, `build` succeeds on both chemistry paths with identical coordinates): EV-BENCH-285
- Negative controls re-run on `main` `b227e00` (13 `src` files differ from the `a8c2fd8` of EV-BENCH-282) with GROMACS 2026.3 on `PATH`: 10 of 10 refuse correctly: EV-BENCH-286
- Validation F Populations B and C re-run on the release source (the recorded results stay the results of record): Population C 453 / 17 / 2 with 452 builds byte-identical; Population B P-xtal/F0 581 / 16 / 3 against 592 / 5 / 3, ten of the eleven changes by the DD-375 hydrogen gate; P-tmpl unchanged: EV-BENCH-287
- The shipped worked example (`examples/protein-ligand-basic/amber`) run end to end on the 0.5.0 release commit `5d7c818`: `md run` exits 0 in about 21 min, all four stages complete, `CITATION.txt` lists ACPYPE and not Meeko: EV-BENCH-288
- Failure-injection comparison, seven single faults injected into the real 3HTB/JZ4 complex, Dock2MD against a scripted no-checks Lemkul-tutorial baseline (acpype GAFF2/bcc, amber14sb/TIP3P): silent success baseline 3 of 7 (exact 95% interval 0.10 to 0.82), Dock2MD 0 of 7 (0 to 0.41); Dock2MD refused 7 of 7, naming the fault in 5; descriptive, injected faults only: EV-BENCH-289
- Redocking re-measurement of `validate-docking` on the corpus, five seeds, Vina 1.2.5, symmetry-corrected top-1 RMSD below 2.0 A (majority of seeds): protocol denominator arm A 5 of 7 pairs, arm B (rebuilt, displaced ligand) 3 of 7; 6 of 8 and 4 of 8 with VAL-011 added, a declared deviation; VAL-012 refused in both arms (Meeko opens the macrocycle); chemistry control 9 of 9 InChI matches; displaced-box control fails 3 of 3: EV-BENCH-290
- Independent stereo check of the DD-242 gate (RDKit, PoseBusters, Open Babel InChI): 18, 17 and 17 of the 18 genuine stereoisomer cases flagged; the InChI routes flag one allene among 578 completed cases, a limit of the ideal-SDF reference; concordance, not an error rate: EV-BENCH-291
- MD-side scope probe (preparation only), 11 real entries, 16 system runs: no component dropped without a statement, no crash, 3 of 13 refusals stop on a scope feature itself; a probe, not a rate: EV-BENCH-292
- Pre-tag re-runs on the 0.5.0 release candidate (T1, T3, T4, T8, Populations B and C): no outcome changed except as explained by the decision ledger; RDKit 2025.09.5 and 2026.03.6 agree on outcomes: EV-BENCH-293
- Re-runs after the MOL2-reference stereo, unspecified-stereo warning and resume-identity fixes (T1, T3, T4, Populations B and C, workstation environment): no outcome changed; the MOL2 fix itself rests on a unit test only: EV-BENCH-294
- Wrong-face ligand hydrogens in stored pre-DD-375 outputs, a fresh run of the 2026-11-07 detector: 304 of 460 Population B P-xtal builds, none after the fix (0 of 447), none in any MD ligand input: EV-BENCH-295
- The eleven registered negative controls through the shipped command line (14 sub-runs, a new study with a pre-run protocol): all refused with the intended typed error, none succeeded, none crashed: EV-BENCH-296
- Execution profiles checked: all three shipped profiles give a correct dry-run plan for run and md run, the local profile with --detach ran a one-ligand docking end to end, SSH and Slurm were not run on a live host: EV-BENCH-297
- The shipped SSH and Slurm execution profiles against a real SSH host and a real single-node Slurm (7 of 7 tests; two defects found, DD-482 and DD-483) and a fresh-machine install from the lock files: EV-BENCH-298
- The slow tier and the MD checks (T3, T8) on the frozen main commit `79281d8e`, split over a VM (GROMACS and ACPYPE tests, one environment-dependent failure, issue #563) and the workstation (engine tests, 56 of 56): EV-BENCH-299
- Redocking on an external set (Astex Diverse, 85 complexes, three seeds): `validate-docking` ran 66 of 85 and got a top pose within 2 A on 47 (71 % of those it ran), the same outcome as a standalone Vina and Meeko script on 28 of 30 co-run systems and as published Vina on 62 of 66; 19 typed refusals, no crash; two receptor-preparation findings (#568, #569): EV-BENCH-300
- Docked-pose hand-over (32 Astex systems, 250 and 255 Vina poses, ligand prepared by Meeko or by Open Babel): Dock2MD returned the declared ligand on all 505 poses with no refusal; Meeko export equalled it on Meeko-prepared poses and refused or crashed on all Open Babel-prepared ones; Open Babel conversion reproduced none: EV-BENCH-301
- Required-interaction filtering against LigGrep (32 Astex systems, 132 crystal-derived hydrogen-bond tests, 1,043 test-pose rows): the tools agree on 71 % of rows; Dock2MD is the stricter; the test definition favours LigGrep, so no accuracy ranking is claimed: EV-BENCH-302
- Required-interaction filtering against LigGrep, tests defined by PLIP on the crystal complex (80 tests in 31 systems, of which 77 tests in 30 systems gave 612 usable test-pose rows; LigGrep cannot read the poses of the other system): the tools agree on 81 % of rows and pass near-native poses equally often (80 %); the test definition favours Dock2MD, so no accuracy ranking is claimed; corrects EV-BENCH-302 for the unreadable system (agreement 72 %): EV-BENCH-303
- Layer validation on 32 Astex systems (reproducibility of `run`, interrupt and resume, search-box provenance in four modes, interaction similarity against the Vina score, engine contract): same-seed outputs identical in 32 of 32 and equal to `validate-docking` in 30 of 30; six real interruptions all resumed to the uninterrupted result and a changed-seed resume was refused; reported boxes equal recomputed boxes in four modes; similarity descriptive on 5 systems (upper bound, no benefit shown); 15 engine runs without a crash; three issues filed (#581 to #583): EV-BENCH-304
- Meeko receptor preparation fails intermittently on receptors that build a residue template (7 of 360 runs on 18 Astex receptors, 1.9 %; two FAD receptors; all one error; every successful output identical): a repeat cannot change a result, the basis of DD-489: EV-BENCH-305
- Negative controls (`NEG-001..011`) re-verified on `v0.5.0` RC (`6d2b94f2`): Python probes `11/11` pass and CLI `11/11` `refused-intended` (`14` runs, `0` crashes) across `RDKit 2026.03.6` and `RDKit 2025.09.5` with `GROMACS 2026.3`: EV-BENCH-306
- Astex Diverse (`85` complexes x `3` seeds) `v0.5.0` release study (`c69c356f`, `src/` `6d2b94f2`): `68` ran (`17` refused, `0` crashed), `48/85` ITT (`48/68` `70.6%` ran) `<= 2.0 A`, `57/68` (`83.8%`) best-of-9, `68/68` PoseBusters `0.6.5` & complex PDB valid, `2/2` DD-489 retries: EV-BENCH-307
- MOL2 reference stereogate on `138` registry cases (`6d2b94f2`): `0` crashes, `12/12` conflicts refused (`9` stereo, `3` `FileParsingError`), `105/105` converter-valid built PDBs verified via CONECT 3-route audit; `#599`/`#600`: EV-BENCH-308
- Multi-worker/multi-cycle `SIGKILL` resume + DD-492..494 (`6d2b94f2`, `1TOW_CRZ` `n=24`): `1`- & `4`-worker 3-cycle resume matches uninterrupted, `5/5` tail refusals byte-intact, overwrite & `dock` provenance/resume pass: EV-BENCH-309
- Release-tree anchor (`6d2b94f2`): `t4_gated` (`138`), Pop C (`472`), Pop B (`600`x2) in `RDKit 2026.03.6`+`2025.09.5`; ws T4 (`610`), T8 (`11+5`), T3 (`20.3 min`, `#602`), Draft H (`13` steps), T9: `EV-BENCH-310`
- Post-issue fix verification (#596/#599/#600/#602, DD-495..497, `334f221b`): N1 `0/138` crash, `12/12` gate, `132/132` parity; SIGINT `2.13 s`; NEG `11/11`; T3 CITATION OK: `EV-BENCH-311`
- Exact reconstruction regression: EV-REC-001, EV-REC-003
- PLIP regression: EV-PLIP-001, EV-PLIP-003
- Feature-collapse behavior: EV-PLIP-002
- Synthetic metric-validation cases: EV-RET-001–003, EV-FP-003
- Determinism: EV-DET-001–003, EV-POLICY-012, EV-REQ-012, EV-IDENT-007
- Failure isolation: EV-FAIL-001–003
- Provenance integrity: EV-PROV-003–008, EV-POLICY-007–008, EV-POLICY-014, EV-REQ-009, EV-REQ-013
- Feature-policy filtering correctness (real CID 3152 PLIP): EV-POLICY-009–011, EV-POLICY-013
- Required-feature evaluation correctness (real CID 3152 PLIP): EV-REQ-007–008, EV-REQ-010–011
- Compound-identity matching correctness (real CID 3152 PLIP + real 1,735-compound dataset): EV-IDENT-008–009
- PDBQT embedded-SMILES reconstruction/PLIP/FeaturePolicy correctness (real compound, real receptor): EV-CHEM-005, EV-CHEM-007–008
- PDBQT atom-type parsing fix and real 1,735-compound benchmark re-verification: EV-HARDEN-001, EV-HARDEN-003
- Fixed-schema round-trip (including the two-dataset reuse test) and run-manifest correctness (real dataset): EV-HARDEN-004, EV-HARDEN-006
- Corrected identity-level funnel arithmetic and non-double-counted screen manifest composition (real dataset): EV-HARDEN-009, EV-HARDEN-010
- Docking-engine adapter extraction: zero-behavior-change confirmation on real DHODH benchmark and full regression suite: EV-ADAPT-005
- Real rDock/rxDock fixture (PDB 1YET/geldanamycin): multi-record parsing/ranking, score-family detection, native-chemistry-vs-reference-ligand agreement, end-to-end reconstruction/PLIP/fingerprint/selection: EV-ADAPT-006, EV-ADAPT-009–010
- Real Smina/GNINA fixtures (CID 3152): atom-grammar reuse, score-line syntax, MODEL-order ranking behavior, configurable GNINA primary score with mandatory re-ranking, raw-score audit provenance, end-to-end reconstruction/PLIP/fingerprint/selection, real higher-is-better closure of EV-LIMIT-028: EV-ADAPT-012–015
- Real ~490,000-entry Glide `_pv.maegz` inspection and `DockingUnit` abstraction: zero-behavior-change confirmation on the full 474-test regression suite, plus 10 new synthetic-adapter tests proving the container-backed path itself: EV-ADAPT-016
- Real Glide fixture (small, real, committed subset spliced from the ~490,000-entry production file): real semantics audit resolving identity/pose/score ambiguity, real native-chemistry reconstruction/PLIP/fingerprint/selection, real single-container-file discovery dispatch, two real before/after O(N^2)->O(N) performance fixes confirmed by direct measurement, a real full-file chemistry-signature-collision audit hardening the identity contract, real resumable-cache non-monotonic-access validation, a real full-file nitrogen-stereo pose-dependent-artifact audit, zero regressions on the full 512-test suite: EV-ADAPT-017–020
- Real, self-generated AutoDock4 fixture (real AutoDock4 4.2.6/AutoGrid4 4.2.6, 20 independent GA runs against the established real CID 3152 receptor): real DOCKED:-section format audit, real raw-order-not-rank-order finding, real cluster-representative-section atom-type-corruption finding, real end-to-end reconstruction/PLIP/fingerprint/selection, real Ki unit-auto-scaling normalization, zero regressions on the full 540-test suite: EV-ADAPT-021
- Real docking-execution input/preparation audit: real SDF/MOL2/PDBQT chemistry-loss comparison (CID 3152), real receptor-identity and receptor-conversion-tool comparison (`Final.pdb`/`Final.pdbqt`), a real reproduced `rbcavity` receptor-dependent segfault, real ligand-conversion-route and MMFF94/UFF force-field experiments (including a real silent-arbitrary-stereochemistry hazard), a real 14-row `smiles.xlsx` tabular-library audit, and one real end-to-end Vina execution on a table-derived, Meeko-prepared ligand: EV-PREP-001–011
- Real end-to-end MD subsystem verification: real ACPYPE/CGenFF parameterization, real `gmx grompp`/`mdrun` through all four stages (complex and apo modes, both force-field families), real PLIP/MDAnalysis trajectory analysis, a real interrupted-mid-run `mdrun -cpi` continuation, and a real manifest-level confirmation that Quick MD CLI overrides land exactly while untouched values retain `ExecutionPolicy`'s real defaults: EV-MD-003, EV-MD-005–018
- Real end-to-end ranking-redesign verification (real `vina` binary): soft-eligibility `penalize` mode never gating, real non-negative `hydrogen_bonds` counts, deterministic `binding_site_coverage`: EV-RANK-008–011

### Supplementary
- CLI validation: (see `tests/integration/test_cli_contract.py`; not separately assigned an evidence ID in this checkpoint -- recommend `EV-SAFE-1xx` if formally needed later)
- Output-preflight tests: EV-SAFE-001–005
- Schema migration behavior: EV-PROV-003, §16 migration discussion (prior provenance-checkpoint report)
- Detailed fixture definitions: `tests/fixtures/cid3152/*`, `tests/fixtures/docking_scores/1771653_out.pdbqt` (both git-tracked; renamed from `1771653_six_pose.pdbqt` during the compound-identity checkpoint so its own filename resolves identically to its pre-existing identifier under the new docking-output suffix normalization); `receptor_clean*` (NOT git-tracked -- see EV-REC-104)
- UOX Stage-2 endpoint (pre-registered, four trajectories, never pooled): H5 occupancy 0.992134/0.991601 (reference) against 0.000133/0.000000 (conventional), contrasts 99.20 and 99.16 pp, the section-8 criterion met in both replicas, the section-4 convergence verdicts for all seven components with conventional R1 carrying no comparative claim, the atom-resolved recovery step the declared endpoint required, and three exploratory analyses -- geometry verification, H5 failing on distance rather than angle, and the perturbation localising to Arg176: EV-UOX-009 (§27; frozen artifacts under `/mnt/d/Research_works/Dock2MD/uox_campaign_ops/`, outside the repository)

### Superseded -- keep for provenance, never cite
- EV-BENCH-220 (superseded by EV-BENCH-222), EV-BENCH-221 and EV-BENCH-229 (both superseded by EV-BENCH-230). `PUBLICATION_SCOPE.md` forbids quoting their rates.

### Limitations
- Required beside the results they bound (`PUBLICATION_SCOPE.md`): EV-LIMIT-050 (GNINA's training set covers the targets, so no benefit over GNINA is claimed) and EV-LIMIT-051 (p38-alpha voided by the reference-path check).
- Recorded but not yet triaged for the manuscript's Limitations section: EV-LIMIT-033-040, EV-LIMIT-042-043, EV-LIMIT-045-049 (048 is resolved and kept for history), EV-LIMIT-052-053. Listing them here places them in the map. It does not decide whether the paper cites them.
  - **Triaged 2026-10-23** (manuscript repo `d510ea5`, `LIMITATIONS_VALIDATION.md`; reasons in `positioning/PUBLICATION_READINESS.md` §4.6). **Cited**, as one paragraph on engine adapters that are supported but not individually validated (`PUBLICATION_SCOPE.md` §4): 033-040, 042-043, 045. **Not cited:** 046 and 047 (fixtures used in no reported result), 048 and 049 (resolved), 052 (operational; no claim rests on it), 053 (the paper does not cite CI as evidence). The same commit adds DD-430 to DD-433's negative-control findings beside the safety claim.

**Known staleness note (partially addressed 2026-07-19; further addressed 2026-07-20; a real, pre-existing gap remains for the rest).** The classification was last fully refreshed through `EV-ADAPT-011` (Checkpoint 2, rDock) and `EV-LIMIT-031`. **Update (2026-07-20): the later Smina/GNINA (`EV-ADAPT-012`–`015`), Glide (`EV-ADAPT-016`–`020`), and AutoDock4 (`EV-ADAPT-021`) checkpoints have now been classified** (see the Ready bucket and its own EV-ADAPT-* note above) -- each verified directly against the current repository before classification (real fixtures confirmed present and content-accurate, all 129 real tests across all four engines confirmed passing, all engines confirmed live on the real `--engine` CLI choice), not classified on the strength of the existing write-up alone. `EV-LIMIT-032` through `EV-LIMIT-047`, the `EV-PREP-*` block (docking-execution input/preparation audit), and the `EV-RUN-*` (docking-execution implementation), `EV-BOX-*` (reference-ligand autobox), and `EV-RANK-001`–`007` (master workflow YAML/ranking-layer design) blocks remain unclassified -- **52 IDs, down from 62**, still out of scope for the 2026-07-19 pass (which was scoped to `EV-MD-*`/`EV-RANK-008`–`011` only) and the 2026-07-20 pass (scoped specifically to `EV-ADAPT-012`–`021`, per an explicit, bounded request, not the full backlog). Unlike `EV-PREP-*`, the `EV-RUN-*`/`EV-BOX-*` blocks describe real, implemented, empirically-verified production code (the docking-execution layer and autobox mode both shipped and are exercised by real-binary integration tests per their own entries above) -- when this section is eventually refreshed, those two blocks are plausible "ready for manuscript support" candidates on their own merits, not automatically "technical/internal-only" the way pre-implementation `EV-PREP-*` is. That classification judgment remains deliberately not made -- refreshing the remaining 52-ID backlog remains a separate, still-open task, to be tackled in thematic batches per the user's own explicit preference, not all at once.

### Readiness classification (mutually exclusive; every defined evidence ID appears in exactly one of the three buckets below, regardless of which conceptual section(s) above it is also relevant to)

#### Ready for manuscript support (174 IDs)
EV-MD-001, EV-MD-003, EV-MD-005, EV-MD-006, EV-MD-007, EV-MD-008, EV-MD-009, EV-MD-010, EV-MD-011, EV-MD-012, EV-MD-013, EV-MD-014, EV-MD-015, EV-MD-016, EV-MD-017, EV-MD-018, EV-MD-019, EV-MD-020, EV-MD-021, EV-MD-022, EV-MD-023, EV-MD-024, EV-MD-025, EV-MD-026, EV-MD-027, EV-MD-028, EV-MD-029, EV-MD-030, EV-MD-031,
EV-RANK-008, EV-RANK-009, EV-RANK-010, EV-RANK-011,
EV-VALID-001, EV-VALID-002, EV-VALID-003, EV-VALID-004, EV-VALID-005, EV-VALID-006, EV-VALID-007, EV-VALID-008,
EV-REC-001, EV-REC-002, EV-REC-003, EV-REC-004, EV-REC-101, EV-REC-102, EV-REC-103,
EV-PLIP-001, EV-PLIP-002, EV-PLIP-003, EV-PLIP-004, EV-PLIP-005,
EV-PUBCHEM-001, EV-PUBCHEM-002, EV-PUBCHEM-003, EV-PUBCHEM-004, EV-PUBCHEM-005, EV-PUBCHEM-007,
EV-FP-001, EV-FP-002, EV-FP-003,
EV-RET-001, EV-RET-002, EV-RET-003,
EV-SCORE-001, EV-SCORE-002, EV-SCORE-003, EV-SCORE-004, EV-SCORE-005, EV-SCORE-006, EV-SCORE-007, EV-SCORE-008,
EV-PROV-001, EV-PROV-002, EV-PROV-003, EV-PROV-004, EV-PROV-005, EV-PROV-006, EV-PROV-007, EV-PROV-008,
EV-DET-001, EV-DET-002, EV-DET-003,
EV-SAFE-001, EV-SAFE-002, EV-SAFE-003, EV-SAFE-004, EV-SAFE-005,
EV-FAIL-001, EV-FAIL-002, EV-FAIL-003,
EV-ARCH-001, EV-ARCH-002, EV-ARCH-003, EV-ARCH-004,
EV-POLICY-001, EV-POLICY-002, EV-POLICY-003, EV-POLICY-004, EV-POLICY-005, EV-POLICY-006, EV-POLICY-007, EV-POLICY-008, EV-POLICY-009, EV-POLICY-010, EV-POLICY-011, EV-POLICY-012, EV-POLICY-013, EV-POLICY-014, EV-POLICY-015,
EV-REQ-001, EV-REQ-002, EV-REQ-003, EV-REQ-004, EV-REQ-005, EV-REQ-006, EV-REQ-007, EV-REQ-008, EV-REQ-009, EV-REQ-010, EV-REQ-011, EV-REQ-012, EV-REQ-013, EV-REQ-014, EV-REQ-015,
EV-IDENT-001, EV-IDENT-002, EV-IDENT-003, EV-IDENT-004, EV-IDENT-005, EV-IDENT-006, EV-IDENT-007, EV-IDENT-008, EV-IDENT-009,
EV-CHEM-001, EV-CHEM-002, EV-CHEM-003, EV-CHEM-004, EV-CHEM-005, EV-CHEM-006, EV-CHEM-007, EV-CHEM-008,
EV-HARDEN-001, EV-HARDEN-003, EV-HARDEN-004, EV-HARDEN-005, EV-HARDEN-006, EV-HARDEN-007, EV-HARDEN-008, EV-HARDEN-009, EV-HARDEN-010,
EV-ADAPT-001, EV-ADAPT-002, EV-ADAPT-003, EV-ADAPT-004, EV-ADAPT-005,
EV-ADAPT-006, EV-ADAPT-007, EV-ADAPT-008, EV-ADAPT-009, EV-ADAPT-010, EV-ADAPT-011,
EV-ADAPT-012, EV-ADAPT-013, EV-ADAPT-014, EV-ADAPT-015, EV-ADAPT-016,
EV-ADAPT-017, EV-ADAPT-018, EV-ADAPT-019, EV-ADAPT-020, EV-ADAPT-021, EV-ADAPT-022.

Note on EV-PUBCHEM-007: ready **only** as mechanism-verification evidence (the provenance-tracking mechanism works correctly across the PubChem code path) -- explicitly not as a chemistry-equivalence claim between PubChem-retrieved and local-SDF content (see its own entry).

Note on the EV-POLICY-* block: ready as software-validation/methods evidence for the filtering *mechanism itself* (construction, provenance, determinism, comparison-safety) -- **not** as a claim that any one interaction-type/residue filter is scientifically preferable to another. That choice is analysis-question-dependent (see §14's header note) and is deliberately out of scope for this ledger to adjudicate.

Note on the EV-REQ-* block, and EV-REQ-010 specifically: ready as software-validation/methods evidence for the requirement-evaluation *mechanism itself* (construction, provenance, ALL/ANY math, determinism, FeaturePolicy-incompatibility rejection). EV-REQ-010's real-CID-3152 evidence is ready **only** as confirmation that the mechanism computes the correct result against one real, established fingerprint -- explicitly **not** as evidence of pass/fail differentiation across a real screening library (the corresponding single-real-compound limitation is recorded separately in the known-limitations table above), and `required_feature_pass` must never be read as a biological/pharmacological "hit" claim.

Note on the EV-IDENT-* block, and EV-IDENT-009 specifically: ready **only** as identity/file-matching mechanism evidence -- confirming that dataset-native compound identifiers normalize and pair correctly, including against a real, large local dataset. EV-IDENT-009 alone is explicitly **not** chemistry validation or PLIP-compatibility evidence; that separate confirmation now exists in the EV-CHEM-* block below.

Note on the EV-CHEM-* block, and EV-CHEM-005/EV-CHEM-007 specifically: ready as software-validation/methods evidence for the PDBQT embedded-SMILES reconstruction *mechanism itself* (correct bond order/aromaticity/charge parsing, exact atom-coordinate alignment, exact heavy-atom coordinate preservation, FeaturePolicy/requirement compatibility). EV-CHEM-005 and EV-CHEM-007's real-compound evidence are ready **only** as confirmation that the mechanism produces a correct, self-consistent result on one real compound against one real receptor -- explicitly **not** as a broad-library validation, a biological/pharmacological claim about this specific compound's activity, or evidence that every `.pdbqt` file in existence carries usable embedded-SMILES metadata (the corresponding residual scope limitation is recorded separately in the known-limitations table above).

Note on the EV-HARDEN-* block: ready as software-validation/architecture evidence for the parser fix, eligibility stage, feature-schema mechanism, generic analysis module, run-manifest/timing, and requirement-expression abstraction -- explicitly **not** as DHODH biological evidence of any kind (this ledger records no DHODH biological claim at all; the benchmark that motivated this section is a private, unshipped dataset, not a citable result here). The one incidental non-determinism finding from this same checkpoint is excluded from this block -- see the broader-validation bucket below.

Note on the EV-ADAPT-* block (updated 2026-07-20: EV-ADAPT-012–021 classified into this bucket, closing part of the 62-ID backlog the 2026-07-19 pass explicitly left open): ready as software-validation/architecture evidence for the normalized score object, direction-aware ranking/cutoff mechanism, the adapter protocol/boundary, the discovery-deduplication fix, the completed score-schema migration, the `BuildEngine` adapter-injection fix, the `DockingPose.chemistry` model extension, and the real end-to-end rDock/Smina/GNINA/Glide/AutoDock4 reconstruction/PLIP/fingerprint/selection pipelines (`EV-ADAPT-012`–`021`; verified 2026-07-20: 129 real tests pass across all four, all four engines live on the real `--engine` CLI choice, real committed output fixtures for each) -- explicitly **not** as evidence of GOLD support (not implemented, no other engine beyond the six now covered), explicitly **not** as empirical validation of `ScoreDirection.HIGHER_IS_BETTER` against a broad sample (GNINA's real CNNscore/CNNaffinity terms are the only real higher-is-better closure that exists, per EV-ADAPT-015), and explicitly **not** as a general "docking-engine-native SDF/PDBQT output is always trustworthy chemistry" claim (chemistry-trust confirmation is scoped to specific real systems only -- PDB 1YET/geldanamycin for rDock, CID 3152 for Smina/GNINA/AutoDock4, PDB 6WHA for Glide -- the corresponding residual scope limitation is recorded separately in the known-limitations table above). **Each of Smina/GNINA/AutoDock4's own real evidence is additionally scoped to exactly one real compound/version/configuration** (`EV-LIMIT-032` for Smina/GNINA's raw-order-is-rank-order finding, `EV-LIMIT-041` for AutoDock4's single-GA-configuration scope) -- the same "real but not yet broadly validated" caveat this project's own rDock entries already carry, not a reason to exclude them from this bucket (mechanism/software-validation evidence on one well-audited real system is exactly what this bucket already holds for rDock). GNINA's own real evidence here is specifically about *reading* its output -- a real GNINA binary was used to generate the committed fixture -- distinct from, but no longer separate-and-unresolved relative to, `EV-LIMIT-044`'s original finding about the docking-*execution* layer (`EV-PREP-*`): that finding is now superseded (real GNINA execution, CPU per EV-RUN-009 and GPU per DD-195), so the two capabilities are both real-verified today, just by different evidence.

Note on the EV-MD-* block (added 2026-07-19): ready as software-validation/architecture evidence for the MD subsystem -- real parameterization, preparation, execution-policy validation, simulation orchestration, trajectory analysis, checkpoint continuation, and CLI/YAML productization, each backed by a real test and, where applicable, a real measured number (system sizes, wall times, manifest field values). Explicitly **not** biological or pharmacological evidence about any specific compound's binding, stability, or activity -- every real number here is a software-correctness/reproducibility claim (e.g. "the solvated system has the expected atom count," "the manifest records the value that was actually passed"), never a claim about a ligand's real-world behavior. EV-MD-004 (OpenFF/DD-064B) and EV-MD-002 (the original, since-superseded GAFF2 orchestration, DD-064A) are excluded from this bucket -- see the other two buckets below.

Note on the EV-RANK-008–011 block (added 2026-07-19): ready as software-validation/architecture evidence for the ranking-configuration-vocabulary redesign mechanism itself (schema equivalence, soft-eligibility scoring, new metric computation, documentation/template migration) -- explicitly **not** as a claim that any one ranking metric or eligibility mode is scientifically preferable to another, the same scope boundary the pre-existing EV-POLICY-*/EV-REQ-* blocks already observe.

#### Requires broader benchmark/validation before manuscript use (7 IDs)
EV-PLIP-101 (N=4, one divergence -- explicitly a preliminary observation, not a validated benchmark), EV-PLIP-102 (DHODH top-20% library-scale run, N=294 successful compounds, single run/no replicates, not independently reproducible from repository contents), EV-REC-104 (non-committed fixtures), EV-PUBCHEM-006 (single one-time live external-service check -- see its own entry for what it may and may not be read to imply), EV-PUBCHEM-101 (not independently reproduced), EV-HARDEN-002 (single real compound, 5 runs -- a preliminary observation of non-determinism, not a validated prevalence estimate), EV-MD-004 (added 2026-07-19, note updated same day after DD-081 shipped `OpenFFBackend`: this entry itself remains accurate as a record of the earlier, research-only DD-064B investigation -- no code existed at that time -- but is no longer the current state of OpenFF support; see EV-MD-019 for the real, shipped implementation, correctly classified in the Ready bucket above).

#### Technical/internal-only, not intended for manuscript citation (33 IDs)
EV-LIMIT-001 through EV-LIMIT-031 (all 31 known-limitations entries -- acknowledged gaps/constraints, not results to cite), EV-PERF-001 (a source-inspection-verified implementation detail -- sequential processing architecture -- not itself an empirical result suitable for a Results section; §11 as a whole states no performance benchmark exists at all; update 2026-10-31: `EV-BENCH-245` and `EV-BENCH-248` now measure per-pose cost and a two-size timing on one target, so §11's statement is superseded), EV-MD-002 (added 2026-07-19: DD-064A's original GAFF2 orchestration, superseded by DD-064A-R/EV-MD-003 within days -- `GAFF2Backend`/`AmberToGromacsExporter` no longer exist in `src/dock2md/`; kept for provenance/historical completeness only, not citable as evidence of current software behavior).

**Arithmetic check (recomputed 2026-07-19, extended same day with DD-081, then again with DD-082/DD-083, then again with DD-085, then again 2026-07-20 with EV-PLIP-102, then again 2026-07-20 with EV-ADAPT-012–021):** 156 + 7 + 33 = 196 classified IDs (up from 159 at the last full refresh -- the +37 delta is the 22 new `EV-MD-*`/`EV-RANK-008–011` entries from the MD/ranking-redesign backfill, `EV-MD-019` added for DD-081, `EV-MD-020`/`EV-MD-021` added for DD-082/DD-083, `EV-MD-022` added for DD-085, `EV-PLIP-102` added for the reviewed/committed DHODH benchmark, and 10 pre-existing but previously-unclassified IDs -- `EV-ADAPT-012`–`021` -- newly classified into the Ready bucket, closing part of the 62-ID backlog; unlike every other delta here, these 10 are NOT new IDs, just newly classified ones, so they add to the classified count without adding to the total unique-ID count below. No pre-existing ID was reclassified out of its prior bucket, only EV-MD-004/EV-MD-011/EV-MD-014/EV-MD-016/EV-MD-018's own notes were updated to point readers to EV-MD-019/EV-MD-021 as applicable). No ID appears in more than one readiness bucket.

**Recomputed total (2026-07-11 bookkeeping refresh, by direct count against then-current HEAD `9a63572`):** 221 unique defined evidence IDs existed at that time (174 `###`-headed entries + 47 `EV-LIMIT-*` known-limitations table rows) -- not 159. The 62-ID gap (221 - 159) was exactly the set of IDs named in the Known staleness note above: `EV-PREP-001`–`012` (12), `EV-RUN-001`–`012` (12), `EV-BOX-001`–`005` (5), `EV-RANK-001`–`007` (7), `EV-ADAPT-012`–`021` (10), and `EV-LIMIT-032`–`047` (16). Those 62 IDs were unclassified as of the 2026-07-11/2026-07-19 refreshes; 10 of them (`EV-ADAPT-012`–`021`) were classified on 2026-07-20 (see the Third update above) -- 52 remain unclassified today.

**Second recomputed total (2026-07-19, MD/ranking-redesign backfill, extended same day with DD-081, then again with DD-082/DD-083, then again with DD-085, then again 2026-07-20 with EV-PLIP-102):** 248 unique defined evidence IDs exist in the ledger today (221 from the 2026-07-11 count + 27 new: `EV-MD-001`–`022` (22), `EV-RANK-008`–`011` (4), and `EV-PLIP-102` (1)). All 27 new IDs were classified into a readiness bucket immediately upon creation (see above) -- the ledger's classified total was therefore 186 (159 + 27) as of that point.

**Third update (2026-07-20): `EV-ADAPT-012`–`021` (10 IDs, already counted in the 248 total above -- they existed as written entries since the original Checkpoint 3/4/5 work, just never classified) newly classified into the Ready bucket.** These are not new IDs and do not change the 248 total; they close 10 of the 62 previously-unclassified backlog IDs named in the Known staleness note above. Classified total is now 196 (186 + 10); unclassified backlog is now 52 (62 - 10): `EV-PREP-001`–`012` (12), `EV-RUN-001`–`012` (12), `EV-BOX-001`–`005` (5), `EV-RANK-001`–`007` (7), and `EV-LIMIT-032`–`047` (16) -- `EV-ADAPT-012`–`021` removed from this list, everything else unchanged. 196 + 52 = 248, matching the total exactly.

**Fourth update (2026-07-20): `EV-MD-023` (DD-087, a real bug found and fixed while setting up the cross-ecosystem consistency experiment) and `EV-MD-024` (the cross-ecosystem consistency experiment itself) added, both classified into the Ready bucket immediately upon creation.** Two new IDs -- total is now 250 (248 + 2); classified total is now 198 (196 + 2); unclassified backlog is unchanged at 52. 198 + 52 = 250, matching the total exactly.

**Fifth update (2026-07-20): `EV-MD-025` (DD-080's engine-independent protocol vocabulary freeze) added, classified into the Ready bucket immediately upon creation.** One new ID -- total is now 251 (250 + 1); classified total is now 199 (198 + 1); unclassified backlog unchanged at 52. 199 + 52 = 251, matching the total exactly.

**Sixth update (2026-07-21): `EV-MD-026` (DD-079 Phase D milestone 2: real OpenMM `PreparationBackend`/`SimulationBackend` implementation, apo prep + all four MD stages + checkpoint round-trip verified) added, classified into the Ready bucket immediately upon creation.** One new ID -- total is now 252 (251 + 1); classified total is now 200 (199 + 1); unclassified backlog unchanged at 52. 200 + 52 = 252, matching the total exactly.

**Seventh update (2026-07-21): `EV-MD-027` (Phase D milestones 3-4: user-facing `engine:`/`--engine` selection real end-to-end, real complex-mode OpenMM preparation for GAFF2/OpenFF via DD-088's `SystemGenerator` strategy) added, classified into the Ready bucket immediately upon creation.** One new ID -- total is now 253 (252 + 1); classified total is now 201 (200 + 1); unclassified backlog unchanged at 52. 201 + 52 = 253, matching the total exactly.

**Eighth update (2026-07-21): `EV-MD-028` (Phase D milestone 5: manifest completion, crash-interruption resume, real trajectory output, force-field-derivation fix) added, classified into the Ready bucket immediately upon creation.** One new ID -- total is now 254 (253 + 1); classified total is now 202 (201 + 1); unclassified backlog unchanged at 52. 202 + 52 = 254, matching the total exactly.

**Ninth update (2026-07-22): `EV-MD-029` (D.6a: real GROMACS-vs-OpenMM scientific validation across 5 independent runs, box-size/residue-id bug fixes, open density finding) added, classified into the Ready bucket immediately upon creation.** One new ID -- total is now 255 (254 + 1); classified total is now 203 (202 + 1); unclassified backlog unchanged at 52. 203 + 52 = 255, matching the total exactly.

**Tenth update (2026-07-28): backfill of `EV-ADAPT-022` (DD-096, native GOLD support), `EV-MD-030` (DD-099, CHARMM-GUI-prepared systems under GROMACS), `EV-MD-031` (DD-100, post-simulation analysis suite), and `EV-VALID-001`/new §25 (DD-097, `dock2md validate-docking`) -- all four DDs had shipped, tested, and real-verified between 2026-07-26 and 2026-07-27 but carried zero evidence-ledger entries until a release-readiness audit surfaced the gap.** Each entry verified directly against current repository state before being written (real test counts re-run: 22 `test_gold_parser.py`, 17+6 `test_redocking_validation.py`/`test_cli_validate_docking_command.py`, 3+19 `test_charmm_gui_gromacs.py`/`test_charmm_gui_project.py`, 6 real-fixture `test_analysis_engine_real.py` plus 12 unit tests across the DD-100 analysis modules -- 89 tests total confirmed passing in this pass, not assumed from prior write-ups alone). Four new IDs -- total is now 259 (255 + 4); classified total is now 207 (203 + 4), all four classified into the Ready bucket immediately upon creation; unclassified backlog unchanged at 52. 207 + 52 = 259, matching the total exactly.

**Eleventh update (2026-07-31): backfill of `EV-VALID-002` through `EV-VALID-008`, the real, per-system validation-corpus evidence (`docs/VALIDATION_CORPUS.md` VAL-001 through VAL-009, all real acquisition/docking/MD, completed 2026-07-29 through 2026-07-31) -- `EV-VALID-001` (DD-097, the redocking-protocol tool itself) was backfilled in the Tenth update above, but the real validation RUNS produced with it and with the rest of the MD pipeline were not.** Each entry cross-references `docs/DESIGN_DECISIONS.md` DD-104/105/107/109/110/111/117/119/122/123 where a role's own real run found or fixed a gap (DD-111, DD-123 in particular -- both real, previously-undiscovered defects a purely architecture-level test could not have surfaced). Seven new IDs, all classified into the Ready bucket immediately upon creation (real, complete, non-degenerate results in every case) -- total is now 266 (259 + 7); classified total is now 214 (207 + 7); unclassified backlog unchanged at 52. 214 + 52 = 266, matching the total exactly. The `#### Ready for manuscript support` header count (previously stale at "161 IDs" since at least the Third update above, despite `EV-MD-023`–`031`/`EV-ADAPT-022`/`EV-VALID-001` all having been added to the literal list since then without the header being recounted) is corrected in the same pass to the real, directly-counted total: 174 IDs (167 pre-existing + 7 new).

**Twelfth update (2026-09-22): backfill of 31 evidence entries that existed but were cited nowhere in this map, plus the new `EV-UOX-009`.** Found by asking whether the UOX campaign's documentation matched the ranking campaign's, and then counting instead of assuming. The map's row format uses en-dash *ranges* (`EV-PREP-001-011`), so a naive scan for explicit IDs overstates the gap; with ranges expanded the true set was **31 entries across five areas** -- `EV-BOX-002`-`005`, `EV-PREP-012`, `EV-RANK-002`-`007` and `EV-RANK-012`, `EV-RUN-002`-`008` and `EV-RUN-010`-`012`, and `EV-UOX-001`-`009` -- each now cited in the Methods or Results list above. **The `EV-UOX-*` area had been entirely absent from this map**, so the campaign's own benchmark evidence, including the newly added `EV-UOX-009` (the Stage-2 endpoint), could not be found from the manuscript index at all.

**Directly counted, in this pass:** the ledger contains **229** `### EV-*` entries; with ranges expanded (including the `through` form) the map now cites every one of them. That is not every evidence ID, however. Recounted before merge (2026-09-23), the ledger also defines three `## EV-*` entries and 50 `EV-LIMIT-*` table rows, and **six IDs remain cited nowhere in this map**: `EV-BENCH-216`, `EV-BENCH-220`, `EV-BENCH-221` and `EV-LIMIT-048`–`050`. They are not placed here because placing them is a readiness judgement, the same one deferred below for the 31. **These counts do NOT reconcile with the running totals above.** The Eleventh update records *total is now 266 (259 + 7); classified total is now 214 (207 + 7); unclassified backlog unchanged at 52*, and `214 + 52 = 266` checks out arithmetically -- but the ledger as it stands contains **229** entries, not 266. **The `#### Ready for manuscript support` header count (174 IDs) has therefore also not been recounted here**: classifying 31 entries into Ready/not-Ready is a judgement about each entry's evidential completeness, not a bookkeeping step, and it is deliberately left to whoever owns that classification rather than guessed at in a backfill.


**Thirteenth update (2026-09-27): every defined ID is now in the map, and the count is taken directly rather than carried forward.** The ledger defines **289** evidence IDs: 229 `### EV-*` entries, 7 `## EV-*` entries (`EV-BENCH-216`, `220`, `221`, `222`, `228`, `229`, `230`) and 53 `EV-LIMIT-*` table rows. Before this pass, 29 of them were cited nowhere in this map. Six of those had been named above; the others arrived after that recount or were missed by it.
  - **Seven benchmark entries.** They are placed as `PUBLICATION_SCOPE.md` places them: 216 in Methods; 222, 228 and 230 in Results; 220, 221 and 229 under "Superseded -- never cite".
  - **`EV-BOX-001`, `EV-RUN-001` and `EV-RANK-001`.** The Twelfth update started these three ranges at `002`, although none of the three is superseded. That was an off-by-one, and the ranges now start at `001`, so its "the map now cites every one of them" was not quite true.
  - **`EV-LIMIT-033`-`053` other than the cited 041 and 044.** They are in the new Limitations list. 050 and 051 are required by the scope document, and the rest are listed as untriaged.

The direct count covers the Methods, Results, Supplementary, Superseded and Limitations lists plus the three readiness buckets, with ranges expanded. It finds all 289 IDs cited and none cited that is undefined. **The running totals above (266 and earlier) are historical and should not be updated further. Take the count from a direct scan.** The readiness buckets were **not** recounted or extended here. Their headers (174 / 7 / 33) predate at least the benchmark entries, and classifying the backlog is still the owner's judgement, as the Twelfth update said.


**Fourteenth update (2026-09-29): the UOX conventional arm's ligand provenance.** The UOX Stage-2 row above
is unchanged. Its manuscript use now carries a provenance limitation (`EV-UOX-007` addendum, `EV-UOX-009`
addendum): the conventional arm is the neutral, N3-protonated comparator defined by its preserved production
input (`experiments/UOX_4N3M/provenance/production_inputs/`, SHA256 `ebfe4c60…`), generated with Open Babel
3.2.1. The Open Babel build the environment files declare returns a distinct +1 species from the same command,
so the arm is reproducible from that file but not regenerable in the declared environment. No number or
qualification in the map changes.
---

*End of ledger. This document should be updated, not silently superseded, as new evidence is gathered -- entries above should be corrected or reclassified rather than deleted if later found inaccurate.*

## 27. UOX Chemistry-Fidelity Benchmark Evidence (EV-UOX-*)

Evidence gathered while qualifying the urate-oxidase / 8-azaxanthine
chemistry-fidelity benchmark (`docs/UOX_BENCHMARK_PREREGISTRATION.md`),
before any production MD. Every number below was measured from real
CHARMM-GUI / CGenFF output files, not from documentation or
recollection.

### EV-UOX-001 -- CGenFF silently neutralizes a correctly-declared anionic heteroaromatic
- **Category:** MD / VALID / EXTERNAL-TOOL
- **Claim:** CGenFF program version 4.0 (via CHARMM-GUI Ligand Reader &
  Modeler) parameterized the N3 monoanion of 8-azaxanthine as a
  **neutral** species. The output topology declares
  `RESI az1 0.000`, and its 13 atom charges sum to `-0.0000`, for a
  molecule whose formal charge is **-1**. **No warning of any kind was
  emitted** -- not in `az1.log`, not in `ligandrm.out`. The molecular
  *connectivity* was preserved correctly (13 atoms, exactly 2 hydrogens,
  on N1 and N9, with N3 bare), so the result passes every superficial
  check; only the charge sum reveals the loss.
- **Evidence class:** VERIFIED EMPIRICALLY -- real CHARMM-GUI jobs
  `charmm-gui-8838026338` (mol2 upload) and `charmm-gui-8838062118`
  (SDF upload), both retained under
  `benchmark_data/Validation_MD_Simulation/charmm_gui_jobs/`.
- **Exact result:** `RESI az1 0.000 ! param penalty= 102.900 ; charge
  penalty= 42.828`. Sum of the 13 `ATOM` charges = `-0.0000`. The
  deprotonated N3 was assigned CGenFF atom type **`NG2D1`** -- a neutral
  sp2 imine nitrogen (N=C) -- rather than an anionic aromatic nitrogen.
  That single mis-typing is the mechanism of the charge loss.
- **Ruling out our own input as the cause:** the formal charge was
  declared, and survived, at **every** stage before CGenFF. The uploaded
  SDF carries the standard MDL block `M  CHG  1   4  -1`; CHARMM-GUI's
  own internal mol2 conversion carries
  `@<TRIPOS>UNITY_ATOM_ATTR / 4 1 / charge -1`; the mol2's partial-charge
  column sums to **exactly `-1.0000`**; and CHARMM-GUI's own perceived
  structures (`drawing.mol`, `drawing_3D.mol`,
  `*_H.mol`) all return canonical SMILES
  `O=c1[n-]c2[nH]nnc2c(=O)[nH]1` with `GetFormalCharge() == -1`. Both a
  mol2 upload and an SDF upload produced byte-identical penalties, so the
  file format is not the variable.
- **Interpretation:** the loss is inside CGenFF's atom-typing/charge
  assignment, not in the handoff and not in CHARMM-GUI's perception.
  Every reasonable signal a tool could read was present and was ignored.
- **Potential manuscript use:** Results -- direct evidence that
  chemistry-aware ligand preparation is **necessary but not sufficient**:
  a downstream parameterization step can silently discard a correctly
  established protonation state, with no error, producing a simulation of
  a different molecule than the one prepared.

### EV-UOX-002 -- The failure is specific to the anion, not to the scaffold
- **Category:** MD / VALID / EXTERNAL-TOOL
- **Claim:** The same scaffold, prepared as the **neutral** species, is
  parameterized by the same CGenFF version essentially perfectly. The
  contrast is not marginal: it is roughly a factor of 30 in both penalty
  measures.
- **Evidence class:** VERIFIED EMPIRICALLY -- CHARMM-GUI jobs
  `charmm-gui-8838062118` (AZ1, monoanion) and `charmm-gui-8838218720`
  (AZ0, neutral), both from SDF uploads through the identical route.
- **Exact result:**

  | | AZ1 -- monoanion | AZ0 -- neutral |
  |---|---|---|
  | atoms / hydrogens | 13 / 2 | 14 / 3 |
  | declared `RESI` charge | **0.000** (should be -1) | 0.000 (correct) |
  | **param penalty** | **102.900** | **3.000** |
  | **charge penalty** | **42.828** | **1.690** |
  | atoms with charge penalty > 10 | **9 / 13** | **0 / 14** |

- **Interpretation:** CGenFF covers 8-azaxanthine's neutral form
  excellently -- a param penalty of 3.0 is an essentially exact analogy
  match. The anionic form is both mis-charged and, by CGenFF's own
  published guidance (penalties above 50 require validation and
  optimization), **parameterized unreliably even setting the charge
  aside**. The tooling is therefore systematically better at the
  chemically *incorrect* species than at the experimentally observed one.
- **A distinction worth preserving:** the 102.900 penalty is CGenFF
  **succeeding** at self-assessment. It reported, loudly and
  quantitatively, that it was struggling -- and that report is part of
  how this defect was found at all. So CGenFF's two behaviours here are
  opposite in kind and must not be blurred: it was **honest about its
  uncertainty** while **silently emitting the wrong formal charge**. The
  failure is one of *representation*, not of *detection*. Stating it as
  "the tool gave no warning" would be false and would undercut the same
  penalty numbers this entry rests on. It also means the move to GAFF2
  costs a genuine diagnostic -- see `EV-UOX-002`'s companion note in
  `UOX_BENCHMARK_PREREGISTRATION.md` §4.1, second accepted cost.
- **Potential manuscript use:** Results / Discussion -- a quantified,
  reproducible instance of force-field-tooling bias toward conventional
  neutral ligand states. This is a stronger and more general finding than
  a per-interaction occupancy difference, because it identifies a
  mechanism by which chemistry fidelity is lost *before* any dynamics.

### EV-UOX-003 -- CHARMM-GUI's structure preview is a re-embedded depiction, not the input pose
- **Category:** MD / EXTERNAL-TOOL / UX
- **Claim:** CHARMM-GUI's Ligand Reader preview renders
  `drawing_3D.mol`, a **re-embedded conformer centred near the origin**,
  and a separate flat 2D depiction -- neither is the uploaded crystal
  pose. This looks like the chemistry changed when it has not.
- **Evidence class:** VERIFIED EMPIRICALLY -- centroid of our uploaded
  crystal-pose ligand `[-31.08, 21.30, -14.88]`; `drawing_3D.mol`
  centroid `[0.74, -0.65, 0.23]`; `*_2D.mol` centroid
  `[-16.65, 11.41, 0.00]` (planar, z = 0). The job's real output
  structure `ligandrm.pdb` returns to centroid
  `[-31.08, 21.30, -14.88]`, i.e. the input pose is retained.
- **Interpretation:** a depiction artifact, not a chemistry change --
  confirmed by the identical canonical SMILES in EV-UOX-001. Recorded
  because it is a real and reasonable source of alarm when visually
  inspecting a job, and because distinguishing it from a genuine
  perception failure required checking SMILES and coordinates
  separately.
- **Potential manuscript use:** Supplementary Methods -- a caution for
  anyone validating ligand parameterization by visual inspection.

### EV-UOX-004 -- CGenFF renames ligand atoms, breaking name-based interaction mapping
- **Category:** MD / EXTERNAL-TOOL
- **Claim:** CGenFF renamed every ligand atom sequentially per element,
  despite the uploaded file carrying unique, crystallographic atom names.
  The pre-registered interaction set is written in the crystal's names,
  so the mapping between it and the produced topology is broken and must
  be reconstructed positionally.
- **Evidence class:** VERIFIED EMPIRICALLY -- uploaded names
  `N1 C2 O2 N3 C4 C5 C6 O6 N7 N8 N9 HN1 HN9`; produced topology names
  `N1 C1 O1 N2 C2 C3 C4 O2 N3 N4 N5 H1 H2`. `az1.log` records
  `readmol2 warning: non-unique atoms were renamed`, although the
  uploaded names were in fact unique.
- **Exact result:** the pre-registered anchor's ligand atom, crystal
  **`N3`**, becomes topology **`N2`**; crystal `N7`/`N8`/`N9` become
  `N3`/`N4`/`N5`. A name-based lookup would therefore silently resolve
  the anchor to the wrong atom.
- **Interpretation:** relevant to DD-204's external-reference interaction
  scoring, which matches on atom names. Any CGenFF-derived topology needs
  an explicit crystal-name to topology-name map, established by atom
  order or coordinates, not by name equality.
- **Potential manuscript use:** Supplementary Methods -- atom-identity
  bookkeeping across parameterization tools.

### EV-UOX-005 -- GAFF2/AM1-BCC parameterization sanity check on both arms
- **Category:** MD / VALID
- **Claim:** The replacement force field selected by the §4.1 amendment
  represents both arms correctly and, unlike CGenFF, **without bias
  between them**. Checked on four independent axes before the amendment
  was allowed to stand.
- **Evidence class:** VERIFIED EMPIRICALLY -- `acpype`/`antechamber`/
  `parmchk2` output for both arms under
  `experiments/UOX_4N3M/` construction qualification, re-run 2026-09-03.
- **Exact result, axis by axis:**

  1. **Net charge.** Reference arm `sum(q) = -1.0000 e` over 13 atoms;
     conventional arm `0` over 14. The intended -1 survives
     parameterization, which is what CGenFF failed to do.
  2. **Charge distribution is physically sensible, not merely correctly
     summed.** The negative charge is delocalized across the carbonyl
     oxygens and ring nitrogens -- most negative O6 -0.698, N1 -0.624,
     N3 -0.463, O2 -0.433 -- as a deprotonated cyclic amide should be,
     rather than localized as a formal point charge on N3.
  3. **Penalty scores show no asymmetry between arms.** `parmchk2` max
     penalty **31.9 for the anion and 31.9 for the neutral form** -- the
     *same* improper dihedral in both -- with the anion carrying one
     extra flagged term (`nd-cc-o`, 23.5). Compare CGenFF's **102.9 vs
     3.0** (EV-UOX-002), a ~34x bias against the arm the benchmark
     depends on.
  4. **Atom typing differs only where the chemistry differs.** Exactly
     **three** heavy-atom type changes between arms: `cc`->`c` (C2),
     **`nd`->`ns` (N3, the deprotonation site)**, and `cd`->`cc` (C4).
     All three are at or immediately adjacent to N3; nothing distant
     changed. A difference appearing elsewhere would have meant the arms
     diverged beyond their declared variable.

- **Interpretation:** the amendment's replacement is not merely "a force
  field that returns the right total charge". It represents the anion
  with a chemically correct delocalized charge, flags its own
  uncertainty at a level indistinguishable from the neutral case, and
  perturbs atom typing only at the deprotonation site. Axis 4 is
  effectively a parameterization-level restatement of §3.1's arm-isolation
  requirement, and it holds.
- **Limitations, stated rather than glossed:** `parmchk2` and CGenFF
  penalties are **not on a common scale**, so 31.9 and 102.9 are not
  directly comparable across schemes -- only the within-scheme comparison
  between arms is meaningful, and that is the comparison made here.
  AM1-BCC remains less extensively validated for delocalized
  heteroaromatic anions than for neutral drug-like molecules; axes 1-4
  are inspections of a specific molecule, not a validation of the method.
- **Potential manuscript use:** Methods -- the pre-run parameterization
  check that licensed the force-field amendment; Results -- axis 3 is a
  second, independent quantification of the CGenFF anion bias, measured
  in a different scheme.

## EV-BENCH-216: Audit of Open Babel (F2) and RDKit (F3) Validation F Comparators

- **Claim:** The 100% SCE rate in Validation F Stage 2 for the Open Babel arm (F2) was primarily caused by protocol misconfiguration rather than software capability, whereas the RDKit arm (F3) represents a true geometry-only bond perception baseline with an expected high failure rate.
- **Evidence:** 
  - `obabel 3.1.1` was executed via `obabel -isdf <lig_file> -osdf -O <out>` without the `-h` flag (missing hydrogens).
  - The input `lig_file` (SDF format) already contained V2000 bond records, meaning Open Babel merely round-tripped existing bonds rather than performing de novo geometry perception.
  - Of 451 SCE cases, 448 failed exclusively on the `HYDROGEN.MISSING` oracle with zero heavy-atom graph errors.
  - Independent testing of `obabel -isdf {lig_file} -osdf -O out.sdf -h` successfully added hydrogens and passed chemistry oracles.
  - The RDKit F3 baseline stripped bonds before `rdDetermineBonds`, crashing on 470 of 512 complexes (91.8%) due to valence violations, correctly evaluating the pure geometry perception challenge.
- **Related:** `DD-216`
- **Correction (2026-09-29): the Open Babel that ran was 3.2.1, not 3.1.1.** This is a dated amendment, found by the 2026-09-29 audit of evidence produced while the canonical `dock2md` env carried the undeclared PyPI `openbabel` 3.2.1 wheel (dist-info dated 2026-08-02; DD-245, DN-014). In that env `bin/obabel` is the wheel's Python entry point and reports `Open Babel 3.2.1 -- Jul 11 2026`, so the binary itself, not only the plugins, was 3.2.1. The declared build (conda-forge `openbabel` 3.1.1, self-reporting 3.1.0) is what CI's `dock2md-ci` env carries.
  - The Evidence line above says "`obabel 3.1.1` was executed". The run reports record otherwise:
    `validation/data/reports/validation_f_stage2_report.yaml` (line 13, run 2026-09-06),
    `validation_f_stage1_pilot_report.yaml` (line 14) and `validation_f_population_b_report.yaml` (line 9) all
    carry `openbabel_version: Open Babel 3.2.1 -- Jul 11 2026`. The F2-h and F2-geom sub-runs
    (`validation_f_development_v2_report.yaml`) record no version; 3.2.1 is inferred from the same env on the
    same day and is **not recorded**.
  - **Build dependence:**
    - Plain F2 is an SDF round-trip whose failures are `HYDROGEN.MISSING`, so it is likely build-independent.
    - F2-geom (coordinate-only perception with `-h`) is plausibly build-dependent.
    - F2-h is unknown.
    - None of them has been re-run on 3.1.1.
  - **Where these results are cited, name the build as 3.2.1 (the undeclared wheel).** No result in this entry
    is changed.

## EV-BENCH-220: Validation F Population B Confirmatory Benchmark (N=600)

- **Claim:** When supplied with authoritative ligand chemistry (`-l <CCD>`), Dock2MD (`dock2md build` / `P-xtal / F0`) achieves 0/600 silent chemical errors (exact 95% Clopper-Pearson CI: 0.00% – 0.61%) and 99.33% end-to-end completion (596/600, exact 95% CI: 98.30% – 99.82%) across an independent confirmatory cohort of 600 diverse protein–ligand complexes (Population B). When operating without reference templates across legacy PDB-compatible complexes (`dock2md reconstruct-ligand` / `P-tmpl / F0`), Dock2MD achieves 98.35% chemically faithful success among identifier-representable inputs (537/546, exact 95% CI: 96.93% – 99.23%), while refusing loudly rather than corrupting silently.
- **Evidence:**
  - Independent candidate cohort ($N=600$) screened from wwPDB deposits (2020–2026), with zero overlap against Population A (Astex Diverse Set and PoseBusters Benchmark Set) or Dock2MD development sets.
  - Frozen manifest: `validation/data/manifests/validation_f_population_b_manifest.yaml` (SHA-256: `632f7a0dc1b4c73ba7e6db2f2fdf401826ea1eb5e9fbbe067c29cbfebe2054ff`).
  - Machine-readable report: `validation/data/reports/validation_f_population_b_report.yaml`.
  - Primary claim (`P-xtal / F0`): 596 CFS (99.33%), 0 SCE (0.00%), 4 non-completion/CRASH (0.67%, comprising 3 format-capacity serial overflow cases >99k atoms in ribosome assemblies `7PNE`, `7K00`, `8G6W`, and 1 transient WSL I/O latency). Max heavy-atom coordinate deviation across all 596 complexes is 0.0000 Å. Stoichiometry and net formal charge match CCD template 596/596.
  - Secondary claim (`P-tmpl / F0`): 537 CFS (89.50% of full $N=600$ cohort; 98.35% among $N=546$ identifier-representable inputs). 54 non-completions were input-representation artifacts caused by legacy PDB 3-character field truncation of modern 5-character CCD IDs (e.g. `A1H0B` $\to$ `A1H`). Exactly 5 genuine algorithmic SCE cases ($0.83\%$ overall, or $0.92\%$ of evaluated ligands) representing coordinate-only bond perception limitations (2 flexible phosphorus `7Y10_PX6`, `8ZAG_POP`; 1 high-symmetry 768-automorphism permutation `9DP5_IHP`; 2 double-bond geometry discrepancies `7XRU_2CF`, `9HKF_PUJ`).
  - Algorithmic safety gates (DD-217): successfully trapped 2 planar/ambiguous stereocenters (`7Z8D_BCL`, `8C87_BCL`, $|v_{\text{norm}}| < 0.10$) and 1 chiral inversion (`9QZ1_ZNZ`), raising loud typed exceptions (`StereochemicalAmbiguityError`, `ChiralInversionError`) rather than outputting silently corrupted chemistry.
  - Tripartite Automated Consistency: Verified programmatically via `tests/unit/test_validation_f_population_b_consistency.py` (13 passed in 16.88s).
- **Related:** `DD-213`, `DD-214`, `DD-217`, `DD-220`, `docs/BENCHMARK_DESIGN.md` §10.18, PR #96 (commit `c18585e`).
- **Correction (2026-09-24, DD-242).** The claim above is superseded where
  it conflicts with the following. The executed report is left unchanged.
  - **"0/600 silent chemical errors" does not hold.** CFS was judged on
    in-memory chiral tags. The output coordinates, which PLIP and MD follow,
    were never compared. Two of the 596 F0 "CFS" builds carried the other
    stereoisomer. A label-independent comparison of each deposit with its CCD
    definition confirms both: 7XRU_2CF (C2=C1 E/Z) and 9DP5_IHP (an inositol
    diastereomer). The pre-DD-242 F0 count is therefore at least 2 SCE in
    600, and the 0.00–0.61% interval must not be quoted. On DD-242 code (all 600 re-run through the same F0 command,
    2026-09-24):
    - 592 build;
    - 3 are refused on stereochemistry (the two above, and 8RPO_A1H2C for
      a C=C twisted into the 60–120° band);
    - 2 stop at the DD-040 metal refusal (7Z8D_BCL, 8C87_BCL);
    - 3 fail on receptor parsing (8FC1_ERY, 8FC2_ZIT, 8FC4_ERY).

    The label-independent test finds no deposit of another stereoisomer
    among the 592 builds.
  - **The F0 CRASH systems are named wrongly above.** The report's four F0
    CRASH entries are 7X81_9LC, 8FC1_ERY, 8FC2_ZIT and 8FC4_ERY, not
    7PNE/7K00/8G6W. The three 8FC* receptors fail to parse ("Unable to
    parse receptor").
  - **"Without reference templates" is wrong for P-tmpl.** The arm runs
    `reconstruct-ligand -c <complex> -l <CCD ideal>`, which is
    template-anchored.
  - **Its "5 genuine algorithmic SCE" are not five algorithmic errors:**
    - 7Y10_PX6 and 8ZAG_POP are phosphate pseudo-centres (achiral, DD-217
      invariant 4);
    - 9HKF_PUJ is an "Unspecified" vs "Unknown" bond-stereo label
      difference;
    - 7XRU_2CF and 9DP5_IHP are deposits that really are another
      stereoisomer.
  - **The three P-tmpl refusals cited as gate successes are not
    demonstrated as correct.** For 9QZ1_ZNZ, the deposit *is* the CCD
    stereoisomer by the label-independent test. For 7Z8D_BCL and 8C87_BCL,
    the "ambiguous centre" is a porphyrin Mg.
  - P-tmpl numbers predate the 2026-09-17 DD-217 repair and DD-242. Rerun
    before quoting.
  - **Superseded for citation by `EV-BENCH-222`** (2026-09-24). Both arms
    were re-run at one commit, and that entry is the one to cite.

### EV-UOX-006 -- Stripping neutron deuteriums discarded the observed histidine protonation, and pdb2gmx mis-assigned the catalytic His256

- **Category:** MD / DEFECT FOUND AND CORRECTED
- **Claim:** The 25 ns gate was, until 2026-09-03, running on a receptor
  whose histidine protonation was assigned by `pdb2gmx`'s hydrogen-bond
  heuristic rather than taken from 4N3M's neutron observation, and that
  heuristic assigned the **wrong tautomer to His256, the H of the
  K10-T57-H256 catalytic triad** named in the pre-registration (§2).
  Found by inspection prompted by the question "which histidine states
  is the GAFF arm using?", not by any automated check.
- **Evidence class:** VERIFIED EMPIRICALLY -- neutron D positions read
  from `4n3m.pdb`; assignments read from the `; residue N HIS rtp XXX`
  lines `pdb2gmx` writes into
  `run_output/prep/receptor_Protein_chain_{A,B}.itp`.
- **Exact result, residue by residue** (both chains of the dimer are
  identical):

  | His | Observed (neutron) | pdb2gmx chose | |
  |---|---|---|---|
  | 19, 86, 93, 116, 118, 200, 265 | NE2-H | HIE | agrees |
  | 95, 98 | both N, +1 | HIP | agrees |
  | 104 | no D on either N | HIE | **unobserved** |
  | **256 (catalytic)** | **ND1-H** | **HIE** | **wrong tautomer** |

- **Root cause.** `experiments/UOX_4N3M/build_system.py` strips all H/D
  as an explicit, counted step (its line 16), which is correct and
  unavoidable: no force field names a deuterium, and DD-209 records the
  sibling defect on the ligand side. But the deuteriums *are* the
  observation -- which nitrogen carries the proton is encoded in nothing
  else -- and once stripped, every histidine reaches `pdb2gmx` as the
  generic `HIS`. Nothing re-encoded the observation, and nothing warned
  that a measured quantity had been replaced by a predicted one. The
  loss was silent in both directions: the topology recorded the choice
  faithfully, but only in a comment nobody was reading.
- **Why it mattered here specifically.** 4N3M was chosen as the exemplar
  *because* its protonation is observed rather than predicted. Falling
  back to a heuristic discards the exemplar's whole advantage, and doing
  so at the catalytic residue is the worst available place for it.
- **Correction, and its standing.** The observed states are now written
  into the receptor as `HID`/`HIE`/`HIP` before it is handed to the
  package, by `experiments/UOX_4N3M/apply_observed_protonation.py`,
  which *derives* the mapping from the neutron file rather than carrying
  a typed table. This is receptor preparation -- an input to Dock2MD,
  the same standing as the conventional arm's ligand prep -- so it
  enters through the template's ordinary `input.complex` key: no new
  config key, no template change, no package change.
- **Verified after correction:** `pdb2gmx` honours the explicit names --
  `; residue 256 HID rtp HID` on both chains of the live run, with
  `residue 95 HIP rtp HIP` unchanged. His104 remains generic `HIS` and
  is assigned `HIE` by the heuristic, deliberately: it carries no D on
  either nitrogen, so its state is **unobserved rather than known**, and
  absence of observation is not evidence of a state.
- **Arm isolation was never breached.** Receptor `ATOM` records are
  byte-identical across arms before and after the correction (sha256
  `15466a2b...` before, `f6c9ec07...` after), with `HETATM` differing by
  exactly one line -- the declared ligand-charge exception of §3.1 and
  nothing else. Both arms carried the same error, so no comparison was
  confounded; what was wrong was fidelity to the reference structure,
  not the contrast between arms.
- **Cost:** ~2 h of L4 time on two superseded partial runs, discarded
  rather than reused. The superseded workspace is retained on the run
  host as `uox_gate.superseded_genericHIS_*`; no data was deleted.
- **Interpretation:** this is a preparation mistake, corrected, not a
  design question -- deliberately filed as evidence rather than as a DD.
  The transferable lesson is narrower than "check protonation": a
  normalisation step that is individually correct (strip D, because no
  force field names it) can destroy the very measurement that motivated
  choosing the structure, and the destruction leaves no trace at the
  point of use.
- **Potential manuscript use:** Methods -- receptor protonation was taken
  from the neutron observation, with His104 disclosed as the single
  heuristically-assigned residue.

---

## EV-BENCH-221: Validation G Stage 3 Gate 6 Prospective 3-Arm Benchmark Execution and Formal Closure (N=120)

- **Claim:** Prospective execution of the pre-registered 3-arm paired benchmark across the frozen $N=120$ cohort (`val_g_stage3.yaml`, SHA-256 `87740c5f...`) was completed under authorized Gate 6 (`--authorized`, `DOCK2MD_GATE6_LIVE_EXECUTION_AUTHORIZED=1`). Dock2MD native pose reconstruction (`DockingPoseParser` + `AtomMapper` + `CoordinateTransfer` + `symmetry_corrected_rmsd`) eliminates AutoDock PDBQT atom-type parsing errors and provides exact symmetry-corrected RMSD evaluation. Native chemical correspondence via `AtomMapper` + `CoordinateTransfer` on `extract_crystal_ligand_and_receptor()` eliminates any atom-permutation coordinate-scrambling risk. Across all $N=120$ complexes (360 complete pipelines: AutoDock Vina, Open Babel, Meeko, ACPYPE, GROMACS), Dock2MD authoritative reference chemistry (Arm 2) achieves a **30.8% MD validity rate (37/120)** for the pre-registered **Primary Endpoint ($P_{\text{MD}} = T_1 \wedge T_2$)** compared to **12.5% for conventional Open Babel (Arm 1, 15/120)** and **12.5% for coordinate-perception control (Arm 3, 15/120)**, representing a **+18.3% absolute validity gain** (McNemar $\chi^2 = 20.0455$, **$p = 7.56 \times 10^{-6}$**). Dock2MD achieved **22 rescues** and **zero regressions** ($n_{10} = 0$) across the entire cohort (exact conditional $\text{OR} = \infty$, 95% Clopper-Pearson CI $[5.4778, \infty)$). The **Supplementary Translational Metric ($P_{\text{MD+EM}} = T_1 \wedge T_2 \wedge T_3$)** achieves identical rates (30.8% vs 12.5%, $+18.3\%$, $p = 7.56 \times 10^{-6}$) due to 100% conditional energy minimization convergence on valid topologies.
- **Evidence:**
  - Frozen manifest: `validation/data/manifests/val_g_stage3.yaml` (SHA-256: `87740c5f5c9c8dc3a94f17fc63a30161f4b0160540796c5666d894db800fd830`).
  - Active execution directory & archive: `/mnt/d/Research_works/Dock2MD/validation_g/stage3/runs/`.
  - Machine-readable closure reports: `validation/data/reports/val_g_stage3_report.yaml` and `validation/data/reports/val_g_stage3_report.json`.
  - Primary Endpoint ($P_{\text{MD}} = T_1 \wedge T_2$): Arm 2 = 30.8% (37/120), Arm 1 = 12.5% (15/120), Arm 3 = 12.5% (15/120). McNemar test on Arm 2 vs Arm 1 discordant pairs ($n_{01} = 22, n_{10} = 0$): $\chi^2 = 20.0455$, $p = 7.56 \times 10^{-6}$, exact conditional odds ratio $\text{OR} = \infty$ (95% Clopper-Pearson CI $[5.4778, \infty)$).
  - Paired Contingency Table ($2 \times 2$): $n_{11} = 15$ (both valid), $n_{01} = 22$ (Arm 2 rescue), $n_{10} = 0$ (Arm 1 only / regression), $n_{00} = 83$ (both invalid).
  - Supplementary Endpoint ($P_{\text{MD+EM}} = T_1 \wedge T_2 \wedge T_3$): Arm 2 = 30.8% (37/120), Arm 1 = 12.5% (15/120), Arm 3 = 12.5% (15/120). Conditional EM convergence ($T_3 \mid T_1 \wedge T_2 = 1$) is 100% (Arm 1: 15/15, Arm 2: 37/37, Arm 3: 15/15), empirically yielding identical rates while remaining methodologically decoupled per §13.5.1.
  - Stratum-by-Stratum Breakdown for MD Validity ($P_{\text{MD}}$):
    * Stratum S1 Baseline ($n=20$): Arm 1 = 35.0% (7/20), Arm 2 = 50.0% (10/20) (+15.0% gain), Arm 3 = 35.0% (7/20).
    * Stratum S2 Symmetry-Stressed ($n=20$): Arm 1 = 5.0% (1/20), Arm 2 = 30.0% (6/20) (+25.0% gain; 6× higher validity), Arm 3 = 10.0% (2/20).
    * Stratum S3 Stereochemically Complex ($n=20$): Arm 1 = 15.0% (3/20), Arm 2 = 20.0% (4/20) (+5.0% gain), Arm 3 = 10.0% (2/20).
    * Stratum S4 Formally Charged ($n=20$): Arm 1 = 15.0% (3/20), Arm 2 = 45.0% (9/20) (+30.0% gain; 3× higher validity), Arm 3 = 15.0% (3/20).
    * Stratum S5 Highly Flexible ($n=20$): Arm 1 = 5.0% (1/20), Arm 2 = 15.0% (3/20) (+10.0% gain; 3× higher validity), Arm 3 = 5.0% (1/20).
    * Stratum S6 Metal-Proximal ($n=20$): Arm 1 = 0.0% (0/20), Arm 2 = 25.0% (5/20) (+25.0% gain; 5 rescues, 0 conventional), Arm 3 = 0.0% (0/20).
  - Secondary Endpoints ($P_{\text{samp}}, P_{\text{rank}}, \Delta\text{RMSD}$):
    * Docking Sampling Recovery ($P_{\text{samp}}$): Arm 1 = 20.8% (25/120), Arm 2 = 20.0% (24/120), Arm 3 = 20.0% (24/120); McNemar $\chi^2 = 0.00, p = 1.000$, $\text{OR} = 0.75$ (95% CI $[0.1099, 4.4333]$).
    * Docking Ranking Recovery ($P_{\text{rank}}$): Arm 1 = 17.5% (21/120), Arm 2 = 12.5% (15/120), Arm 3 = 16.7% (20/120); $\chi^2 = 4.1667, p = 0.0412$, $\text{OR} = 0.00$ (95% CI $[0.0, 0.8493]$).
    * Continuous RMSD Shifts ($N=40$ pairwise complete pairs): Hodges-Lehmann median $\Delta_{\text{best}} = -0.0137$ Å (95% BCa CI $[-0.0941, 0.0264]$, $p = 0.363$), $\Delta_{\text{top}} = -0.0162$ Å (95% BCa CI $[-0.6016, 0.0000]$, $p = 0.065$).
  - Coordinate Identity Invariant (§13.3): Hungarian element-preserving Cartesian match verified $\le 10^{-4}$ Å across all 120 systems.
  - Test Suite Verification: 107/107 Stage 3 tests passed post-remediation (`tests/unit/test_stage3*`, `tests/unit/test_val_g_stage3*`).
  - Pre-Registered Outcome Confirmation: Definitive proof of Outcome B (§13.6). Vina scoring is insensitive to bond-order/protonation errors, but downstream MD parameterization collapses under conventional tools, while Dock2MD rescues systems with $p = 7.56 \times 10^{-6}$.
- **Related:** `DD-236`, `DD-237`, `DD-239`, `docs/BENCHMARK_DESIGN.md` §13.11.
- **Correction (2026-09-24, DD-244, issue #196).** The claim above stands
  where it does not conflict with the following. The executed report is
  left unchanged.
  - **80 of the 120 systems never reached the comparison, and 76 of them
    were excluded by a harness defect, not an external-tool limitation.**
    All three arms record `TOOL_LIMIT` for the same 80 systems:
    - 76 stop at the shared receptor step, where
      `validation/stage3_dispatchers.py` calls `mk_prepare_receptor.py`
      without `--default_altloc`;
    - 4 fail mmCIF ligand extraction.

    The report kept no Meeko output for the 76. Re-running the harness's
    own command on the retained receptors (read-only, 2026-09-24) shows
    Meeko refusing on alternate locations:
    - 75 of the 76 carry altloc records, and none of the 44 receptors that
      passed Meeko does;
    - with the package's DD-121 altloc default (the same rule
      `docking_runner._meeko_prepare_receptor_pdbqt` has applied since
      DD-121), **69 of the 75 prepare successfully**.

    `TOOL_LIMIT` is defined as an external dependency's limitation (§13,
    `BENCHMARK_DESIGN.md`). This was the harness bypassing a limitation the
    package already handles.
  - **Do not quote "30.8% vs 12.5%" as MD validity rates without the
    denominator.** The McNemar result is unaffected, because concordant
    pairs do not enter it. The rates, however, count 80 unevaluated systems
    as invalid for both arms. On the 40 systems that reached the chemistry
    comparison:
    - **Arm 2** (Dock2MD, CCD authority): 37 `VALID`, 1 `PARAM_CORRUPT`,
      2 `PARAM_FAIL`;
    - **Arm 1** (Open Babel): 15 `VALID`, 21 `PARAM_CORRUPT`,
      4 `PARAM_FAIL`;
    - **Arm 3** (geometry control): 15 `VALID`, 22 `PARAM_CORRUPT`,
      3 `PARAM_FAIL`.

    This is a post-hoc restriction and is recorded as a description, not a
    re-scored endpoint.
  - **The secondary ranking-recovery endpoint went against Arm 2**: 17.5%
    (21/120) for Arm 1 vs 12.5% (15/120) for Arm 2, p = 0.041. The closure
    record above reports it without discussion. It must be discussed
    wherever the primary endpoint is quoted.
  - **The Open Babel build behind Arm 1 is not recorded.** Neither the
    report nor any `system_provenance.json` names it. `EV-UOX-007` shows
    3.1.0 and 3.2.1 returning different protonation states from identical
    input and flags. Arm 1's 21 silent errors are therefore
    build-dependent until the build is pinned and reported.
  - **Disposition.** Fix the dispatcher, then re-run the same frozen
    cohort (`val_g_stage3.yaml`, SHA-256 `87740c5f…`) as a correction that
    supersedes this entry, as DD-238 and DD-242 did. Until then, this entry
    is **not citable** for the paper.


---

### EV-UOX-007 -- The conventional arm's ligand reproduces exactly from the deposited structure, but only under Open Babel 3.2.1

- **Category:** MD / EXTERNAL-TOOL / REPRODUCIBILITY
- **Claim:** The conventional arm's ligand (neutral `AZA`, 14 atoms,
  Σq = 0) is fully reproducible from the deposited structures by the
  route `UOX_CONSTRUCTION_QUALIFICATION.md` §6 documents -- but the
  result is **Open Babel version-dependent**. Under Open Babel 3.2.1 the
  route returns the neutral species; under 3.1.0, from the **same input
  file with the same flags**, it returns a **+1 cation**. Neither build
  warns. The artifact the campaign runs was produced by **3.2.1**, so a
  reader re-running the conventional arm in an environment carrying
  3.1.0 silently obtains a different molecule.

- **Evidence class:** VERIFIED EMPIRICALLY -- the full §6 chain replayed
  on 2026-09-14 from `4N3M.pdb` and `7A0L.pdb` fetched from the RCSB,
  and the same input then run through both Open Babel builds.

- **Exact result, step by step:**

  1. **The input regenerates byte-identically.** `build_system.py`
     writes `ligand_AZA.pdb` with md5
     `eb84c093fa153978dbe5b170275fac35` (11 heavy atoms, no `CONECT` --
     `build_system.py:122` joins `ligand_lines + ["END"]`). The copy
     preserved at
     `benchmark_data/Validation_MD_Simulation/provenance/crystal_ligand_heavy_atoms.pdb`
     is the **same file**, md5 for md5. So the input to the conventional
     route is regenerable from the deposited structure, and the
     preserved copy is that input.
  2. **The output reproduces.** `prepare_conventional_ligand.sh -p 7.4`
     on the regenerated input gives a counts line of `14 15` (14 atoms),
     **no `M  CHG` record** (neutral), and the `obabel.log` records the
     **5 x "Failed to kekulize aromatic bonds"** warnings the original
     run recorded. Its **body md5** -- everything after Open Babel's
     timestamp line, which necessarily differs -- is
     **`3ce40f582f8339bef7ad16e66f444840`**, which is **exactly** the
     body md5 of the staged arm 2 `reference_ligand.sdf`
     (`86dae1e227990df60d91f67b81d491a5` in full). The conventional arm
     is therefore provenanced by **reproduction**, not only by record.
  3. **The version dependence.** Same input, same `-p 7.4`:

     | Open Babel | atoms | H | formal charge | kekulize warning |
     |---|---|---|---|---|
     | **3.2.1** (Jul 2026) | **14** | 3 | **0** | yes |
     | 3.1.0 (Nov 2023) | 13 | 2 | **+1** | no |

     The 3.2.1 build is in the local `dock2md` conda environment; the
     3.1.0 build is in `dock2md_clean` on `md-runner`. The campaign's
     conventional ligand matches **3.2.1**.
  4. **Where the third hydrogen lands, measured.** The delivered arm 2
     ligand carries `HN1`, **`HN3`**, `HN9`; arm 1 carries `HN1`,
     `HN9` only. This closes the open item
     `UOX_EXPECTED_INTERACTION_SET.md` §6 recorded -- *"which nitrogen
     actually receives the third hydrogen must be read off the
     conventional arm's own prepared ligand once built, and recorded"*
     -- and confirms the inference §6 flagged as unmeasured: the third
     hydrogen lands on **N3**, so H5's acceptor becomes a donor.

- **Interpretation:** this is the same failure mode `EV-UOX-002`
  recorded for CGenFF, in a second tool and a second place. There, a
  force field silently emitted the wrong formal charge for the anion;
  here, a perception tool silently emits a different protonation state
  depending on its build. Both are invisible to the checks a single-tool
  workflow would run -- the formula and the net charge look self-
  consistent either way -- and both concern the same question this
  benchmark exists to ask: **whether ligand chemistry survives
  preparation, and whether anyone would notice if it did not.**

  It also sharpens the arm definition. §3 rests the conventional arm on
  *"geometry perception + pH model from the pose"*, and records that
  `obabel -h`, `obabel -p 7.0` and `obabel -p 7.4` all return net 0.
  That measurement stands -- and it is a statement about one build. The
  conventional route is not merely chemistry-blind; it is
  **build-dependent**, which is a stronger and less comfortable claim.

- **Limitations, stated rather than glossed:**
  - The comparison is between **two specific builds** (3.2.1 and 3.1.0),
    not a survey. 3.1.1 is also in use elsewhere in the project
    (`EV-BENCH-216`), and was not tested here. No claim is made about
    which release introduced the change, or about Open Babel's behaviour
    beyond this molecule.
  - The mechanism inside Open Babel was not isolated. The observable
    difference is that 3.1.0 emits **no** kekulization warning where
    3.2.1 emits five, so the two builds perceive the aromatic system
    differently; why was not determined.
  - `-h`, `-p 7.0` and `-p 7.4` were **not** re-run across both builds;
    the version effect was established on `-p 7.4`, the mode the
    campaign uses.
  - This entry is a **measurement about the toolchain**. Whether it
    belongs in the manuscript, and in what role, is a decision this
    record does not make.

- **Potential manuscript use:** Methods -- the conventional arm's
  preparation must be reported with its Open Babel version, or the arm
  is not reproducible. Discussion -- an independent instance of the
  chemistry-fidelity loss mechanism, in a different tool class from
  `EV-UOX-002`, with the same signature: silent, self-consistent, and
  invisible to net-charge checks.

- **Action arising:** the Open Babel version is now recorded in
  `docs/UOX_PRODUCTION_RUNBOOK.md` §3 as a reproduction requirement.

- **Addendum 2026-09-29: the "3.1.0" build is the declared
  `openbabel=3.1.1` package.** This is an explicit amendment, recorded
  alongside the text above, which is left as written. It was made while
  implementing DD-280 (DN-014 option c) and requested in the owner's
  review of PR #255. conda-forge's `openbabel-3.1.1` package (build
  `py312hbfe4552_9`, the build every `environment*.yml` resolves) reports
  itself as **"Open Babel 3.1.0 -- Nov 30 2023"**, through both
  `obabel -V` and `OBReleaseVersion()`. Its release string was never
  bumped. That is the "3.1.0 (Nov 2023)" row of the table in step 3.
  Replayed on 2026-09-29 with the same input
  (`crystal_ligand_heavy_atoms.pdb`, md5
  `eb84c093fa153978dbe5b170275fac35`) and the same `-p 7.4`, in a clean
  environment:

  | build | self-report | atoms | H | formal charge | kekulize warning | body md5 |
  |---|---|---|---|---|---|---|
  | conda-forge `openbabel-3.1.1` (`dock2md-ci`) | 3.1.0, Nov 30 2023 | 13 | 2 | **+1** | no | `2318b6eacd7af0d72b313fb17e993140` |
  | PyPI 3.2.1 wheel (canonical `dock2md`, DD-221's shadow) | 3.2.1, Jul 11 2026 | 14 | 3 | **0** | yes | `3ce40f582f8339bef7ad16e66f444840` |

  Both rows reproduce the table in step 3 exactly, and the 3.2.1 body md5
  is the one step 2 recorded for the staged arm-2 ligand. What this
  changes:
  - The limitation above, "3.1.1 … was not tested here", is closed.
    3.1.1 *was* the tested build, under its self-reported name.
  - The claim is therefore stronger than "3.1.0 and 3.2.1 differ". **The
    Open Babel version this project declares returns the +1 cation.**
    The campaign's conventional ligand is neutral only because it was
    produced by the non-declared 3.2.1 in the canonical env (DD-221,
    DD-245). A reader who installs the declared environment and re-runs
    the conventional arm obtains the +1 cation.
  - A self-reported "3.1.0" cannot distinguish the 3.1.1 package from a
    genuine 3.1.0 build. DD-280 compares against the self-report for that
    reason, and states the limitation.

  Not done here: whether the manuscript's conventional arm should be the
  declared build's cation or the campaign's neutral species is a
  scientific decision. This addendum does not make it.

### EV-UOX-008 -- The MD interaction analysis scored foreign PLIP sites and lost the receptor's chain identity, making all seven pre-registered components unmeasurable

- **Category:** MD / DEFECT FOUND AND CORRECTED
- **Claim:** Every R1 `interaction_persistence` / `reference_interactions`
  analysis produced before 2026-09-18 reported **`not_measurable` for all
  seven declared components** (`H1`-`H6`, `S1`) -- not because the
  interactions were absent, but because the complex handed to PLIP
  carried no usable chain identity, and because the normaliser then
  scored every site PLIP reported rather than the ligand's own. Two
  independent defects with a single observable signature. Found by
  scoring the pre-registered set against a completed 100 ns run and
  getting an empty endpoint, not by any automated check.
- **Evidence class:** VERIFIED EMPIRICALLY -- both defects reproduced on
  real campaign frames, the correction verified on the same frames, and
  the corrected measurement re-run over the full 10 001-frame
  trajectories of both R1 arms.
- **Defect 1 -- the ligand's interactions were never perceived at all.**
  `PreparedTrajectory` carried no chain data, and the per-frame complex
  written for PLIP placed every atom in one segment with a single
  placeholder chain. PLIP then perceived the ligand's chemistry correctly
  (4 HBA / 3 HBD) but reported **zero interactions in all eleven
  categories** on frames 0 / 2500 / 7500 -- `interacting_res=[]`,
  `no_interactions=True` -- despite 205 protein atoms within 4.1 A of the
  ligand (minimum 1.768 A). Splitting the protein into chains **A/B** is
  both necessary and sufficient: MOL rows go **0 -> 7** and
  `interacting_res` becomes `['176A','227A','228A','57B']` -- the
  declared components with the chains the pre-registration names.
- **Defect 2 -- foreign sites entered the ligand's keyspace.** PLIP keys a
  site `"{resname}:{chain}:{resnum}"` and emits one site per residue it
  does not recognise as a standard amino acid. Pre-registration section
  4.2 requires the observed AMBER tautomer names `HID`/`HIE`/`HIP`, so a
  receptor carries one such site per histidine, and
  `normalize_interactions` walked **every** site. Measured on a real UOX
  frame: **21 sites**, with **8 distinct non-ligand atom names** appearing
  on the ligand side of the resulting observations. The defect is the
  loop, not PLIP's behaviour: PLIP has no notion of `HIE`/`HID`/`HIP`
  (it is keyed on `HIS`), so a site per unrecognised residue is documented
  behaviour for a protein-protein-capable tool.
- **Exact result, before and after correction** (R1 arm 1,
  `reference_occupancy.csv`, both 10 001-frame trajectories):

  | | before (`b36065f`) | after (pinned `3e3a7fb`) |
  |---|---|---|
  | declared components resolving | **0 of 7** (all `not_measurable`) | **7 of 7** |
  | `not_measurable` rows | **7** | **0** |
  | observed per-feature rows | **311** (contaminated) | **23 / 26** (arm 1 / arm 2) |
  | feature-key chain prefixes | placeholder only | **`A:` and `B:` only** |
  | `frame_0/complex.pdb` sha256 | `0e901c1630035724...` | `331589f7977da335...` |

  The 311 -> 23/26 collapse is defect 2's correction working: with the
  histidine sites excluded, only the ligand's own site contributes
  features. The declared set's own header names H6 as the acid test --
  *"H6 exists ONLY across that interface, so scoring it against a monomer
  is not a low occupancy -- it is NOT_MEASURABLE"* -- and it resolves.
- **Root cause.** Chain identity has no route into the analysis layer:
  `PreparedTrajectory` carries no chain data, and MDAnalysis cannot read
  the campaign `.tpr` (tpx v138 unsupported), so the chains could not be
  recovered from the topology either. The receptor PDB that preparation
  actually ran on is the only place the composition exists, and it was
  not being read. Defect 2 is independent of that: the shared normaliser
  had no caller-side policy about *which* site belongs to the ligand.
- **Correction, and its standing.** DD-238 (merged as `3e3a7fb`, PR #149).
  `PreparedTrajectory` gains an optional ordinal chain composition read
  from the receptor PDB preparation was run on; the per-frame complex is
  split into the real chains before PLIP sees it; and the ligand's own
  site is selected **caller-side**, with a loud guard that refuses to
  score a dataset that is not the ligand's. `plip_runner.py` was
  **deliberately not touched** -- `normalize_interactions` is
  byte-identical and its five non-MD callers are unchanged, so the
  docking paths carry no risk from this correction.
- **Instrument provenance, recorded from inside the environment.** The
  re-analysis was pinned to the merged commit and the resolution proved
  from inside the analysis environment immediately before execution:
  `dock2md.__file__` resolved inside the pinned tree, and
  `plip_runner.py` hashed `4d1cfcac7bda7430...` -- identical to the
  launch commit, which is the check that the shared normaliser really is
  unchanged. The previous instrument is preserved on disk alongside the
  result.
- **All four analyses confirmed, on the same pinned instrument.** The
  correction was applied to both R1 arms and, at the phase-2 boundary, to
  both R2 arms. Every one of the four completed trajectories now reports
  **10 001 PLIP frames, `not_measurable` = 0, and all seven declared
  labels present** (`H1`-`H6`, `S1`):

  | run | frames | `not_measurable` | declared labels |
  |---|---|---|---|
  | `01_arm1_reference_monoanion_r1` | 10 001 | **0** | `H1 H2 H3 H4 H5 H6 S1` |
  | `02_arm2_conventional_neutral_r1` | 10 001 | **0** | `H1 H2 H3 H4 H5 H6 S1` |
  | `03_arm1_reference_monoanion_r2` | 10 001 | **0** | `H1 H2 H3 H4 H5 H6 S1` |
  | `04_arm2_conventional_neutral_r2` | 10 001 | **0** | `H1 H2 H3 H4 H5 H6 S1` |

  R2 completed at `2026-09-18T23:08:32Z` with no process alive, having
  run 6 h 53 m. The pre-registered analysis is therefore computable from
  **all four** trajectories, which is the condition the campaign's own
  sequence places before any endpoint work.
- **Stage-1 v3 re-verification on the corrected data: 0 FAIL rows.**
  B1-B6, C1/C2/C4/C5 PASS; C3 REVIEW, which is the checklist's own
  documented premise issue, not a failure. The B/C rows are
  **byte-identical** to the pre-correction verdict -- an independent
  confirmation that the correction touched the interaction layer only,
  not the trajectory or the geometry.
- **The corrected run is also ~2.2x faster, and that is the correction.**
  Timing `PLIPRunner.analyze()` on the same frame rendered two ways gives
  **4.36 s/frame** on the old single-chain complex against **1.95 s/frame**
  on the corrected A/B complex -- a ratio of **2.24x**, against an observed
  wall-clock ratio of **2.28x** (14 h 32 m -> 6 h 22 m per arm). PLIP does
  substantially more work on a single-chain input while returning nothing
  for the ligand. Both durations are accounted for by the same per-frame
  cost, which is the consistency check that the shorter run is doing less
  useless work rather than reusing data.
- **The pre-correction analysis was preserved, not overwritten.**
  `analysis.broken_pre_dd238_20260918T081140Z` retains all 10 001 PLIP
  frame directories for both R1 arms, with the old instrument beside it,
  so the defect and its correction remain independently auditable.
- **Cost:** ~14.5 h of `c2-standard-8` for the pre-correction analyses
  (whose endpoint was empty), plus ~6.5 h for the corrected re-analysis.
- **Potential manuscript use:** Methods -- the analysis instrument must be
  reported with the chain-identity and site-selection corrections, since
  a run without them returns an empty endpoint that is indistinguishable
  from a genuine absence of interactions. Discussion -- a measurement
  defect whose signature is *silence* rather than an error: every
  component resolved to "not measurable", which reads as a result rather
  than as a fault.
- **Action arising:** the pre-correction analysis is retained as evidence
  and must not be deleted; the corrected analyses are the record for all
  four arms. No occupancy value, contrast or endpoint quantity was
  inspected in producing this entry -- it records measurement validity
  only, and the endpoint remains uncomputed.


## EV-BENCH-228: Reference-Discrepancy Registry execution (N=138, DD-228)

- **Claim:** On 138 pre-registered cases where CCD ideal chemistry and deposited coordinates disagree on stereochemistry, the claim arm (`build --mode md -l <CCD>`, 2026-09-10, `d5d0c36`) reported 138/138 chemically faithful by its tag-based oracle. However, **11 of those 138 outputs had coordinates carrying the other stereoisomer** (7 tetrahedral centres, 4 double-bond E/Z), and **1 more had geometry supporting neither**, all with exit 0. That is the silent outcome the registry was pre-registered to catch. DD-242 now refuses all 12, with 0 false refusals and 0 misses against an independent CIP/E-Z check. On the template-anchored `reconstruct-ligand` arm, the recorded 28 "CRASH" were 14 DD-217 loud refusals plus 14 legacy-PDB identifier truncations. The recorded 9 "SCE" were 4 phosphate pseudo-stereo oracle false positives (including 9IGQ_6YY, resolved 2026-09-24) and 5 real E/Z flips (now refused by DD-242). **Composition:** a label-independent comparison (CCD graph on deposit coordinates, canonical isomeric SMILES) finds only 14 of the 138 entries differing from the CCD anywhere but at a symmetric phosphate P; the registry is not 138 genuine stereochemical conflicts.
- **Evidence:**
  - Frozen registry: `validation/data/manifests/validation_f_population_b_discrepancies.yaml` (138 entries, pool 2,485, frozen 2026-09-06).
  - Executed report: `validation/data/reports/validation_f_discrepancy_registry_report.yaml` (2026-09-10, `d5d0c36`; per-entry output unchanged; `correction_2026_09_23` withdraws `f0_which_authority_won` and the original interpretation note).
  - Rerun on the DD-242 code: `validation/data/reports/validation_f_discrepancy_registry_rerun_dd242.json` (2026-09-23; both arms, per case, classified from each command's own error text, with the independent check described inside).
  - Runner: `validation/run_discrepancy_registry.py`. Artifacts: `/mnt/d/Research_works/Dock2MD/validation_f/discrepancy_registry/` (outside the repository).
- **Potential manuscript use:** Results/Limitations. A tag-based chemistry oracle does not establish that coordinates realise the declared stereochemistry, and on contested stereochemistry that gap was live on the claim path until DD-242. **Not** usable as "the CCD wins" or as an enrichment of no-template errors: both readings are withdrawn in DD-228.
- **Related:** `DD-228`, `DD-242`, `DD-217`, issue #171, `EV-BENCH-220`, `EV-BENCH-216`.


### EV-UOX-009 — Stage-2 endpoint: H5 occupancy, the section-4 qualification, and a receptor-side localisation

  - **What was measured.** The pre-registered Stage-2 endpoint of the UOX 4 x 100 ns
    campaign: the occupancy, over the analysed window 25-100 ns (frames 2500-10000,
    7501 per trajectory), of a declared set of seven protein-ligand interactions, of
    which **H5 = `ARG176(A).NH1 -> AZA.N3`** is the pre-registered anchor. Four
    trajectories, two arms, two independent replicas each, **never pooled**.

    This entry **supersedes the closing line of EV-UOX-008**, which recorded that the
    endpoint remained uncomputed. It does not amend that entry -- the ledger is
    append-only, and EV-UOX-008's account of the DD-238 measurement defect stands as
    written.

  - **Evidence class:** VERIFIED EMPIRICALLY -- computed from the four completed
    production trajectories, with every instrument frozen and hashed **before** the
    values it computes existed, and two invalid earlier runs preserved as evidence.

  - **The pre-registered success criterion is MET, in both replicas.** Reference
    0.992134 / 0.991601, conventional 0.000133 / 0.000000 -- contrasts of
    **99.20 pp** and **99.16 pp** against thresholds of >= 50 %, <= 20 % and
    >= 30 pp.

  - **The section-4 convergence rule qualifies it, and the qualification is part of
    the result.** The rule requires the cumulative average to plateau **and**
    block-averaged SEM not to keep shrinking. Verdicts, and which arm comparisons are
    admissible at all:

    | component | ref R1 | conv R1 | ref R2 | conv R2 | section-4-adequate arm comparison |
    |---|---|---|---|---|---|
    | H1 | A | **NOT** | A | **NOT** | none |
    | H2 | **NOT** | **NOT** | A | **NOT** | none |
    | H3 | A | A | A | A | **R1 and R2** |
    | H4 | **NOT** | **NOT** | A | **NOT** | none |
    | H5 | A | **NOT** | A | A | **R2 only** |
    | H6 | A | **NOT** | **NOT** | A | none |
    | S1 | A | A | **NOT** | **NOT** | **R1** |

    **Conventional R1 is not adequately sampled for H5, so no comparative claim may use
    it.** R2 is unqualified *with respect to the H5 section-4 sampling criterion only* --
    not free of limitations. **Section-4 adequacy is the exception, not the rule: only
    H3 is adequate in all four trajectories.**

    Mechanical note, recorded as a property of the frozen test rather than a reason to
    change it: the two conventional H5 series contain **1** and **0** present frames
    respectively, so block-averaging SEMs are degenerate. That is why conv R1 is flagged
    and conv R2 is not. It is not a difference in the underlying chemistry.

  - **The endpoint required a re-analysis step, and why.** The original analysis retained
    per-frame interaction features at **residue** resolution (`A:ARG176:hydrogen_bond`).
    At that resolution **H1 and H5 collapse into one key**, so the declared endpoint --
    seven separately named components -- **could not be expressed at all**. The
    atom-resolved observations were therefore recomputed from the retained per-frame
    complexes using the **pre-registered geometric criteria**
    (`UOX_EXPECTED_INTERACTION_SET.md` section 3: H-bond d <= 3.5 A and D-H...A >= 130
    degrees; S1 centroid <= 5.0 A and interplanar <= 30 degrees), by a separate
    instrument frozen and hashed before any production value was seen and validated on
    synthetic fixtures first.

    **No MD was re-run. PLIP was deliberately not used** -- its criteria are *tighter*
    than the pre-registered scoring criteria, so a PLIP-derived occupancy would
    under-report. **No threshold was introduced. No package code was changed.**

  - **Three exploratory analyses followed, each under a specification frozen before its
    output existed.** They do not re-score any frame and do not change the endpoint.

    | finding | value |
    |---|---|
    | retained geometry independently verified | 31 sampled frames x 4 trajectories, **0 failures** |
    | H5's failure is a **distance** failure, not an angle one | conv R2: angle passes **84.5 %** of frames, distance passes **0.01 %** |
    | Arg176(A) changes chi1 rotamer, **both** conventional replicates | `trans` 0.11/0.15 -> **0.38/0.54**; within-arm spread 4.1 deg |
    | the ligand is essentially unchanged | tilt vs the Arg176 axis **78.9-82.1 deg** in all four |
    | **the perturbation is localised to Arg176** | Arg176 moves **1.77 A**; every other declared partner and every pre-registered proximal residue moves **<= 0.12 A** |
    | the reference arm preserves the crystal geometry | five of seven within **~0.15 A**, the anchor within **0.02 A**; **H6 (1.18 A) and S1 (0.54 A) do not** |

  - **What the campaign does NOT establish, stated as part of the evidence.** Classical MD
    **cannot transfer a proton**. The N3 protonation state is an *input* to both arms, not
    an observable, so a near-total H5 difference is in part **expected from the topology of
    the two prepared states**. The correct framing, and the central interpretive caveat:

    > **H5 is not a validation of the protonation state. It is a test of the structural
    > consequences of having imposed that protonation state.**

    Not established: that either protonation state is the physically populated one; that
    the protonation difference **causes** the observed structural state; propagation
    beyond the local interaction. **The population question needs protonation energetics
    or proton transfer -- constant-pH MD, QM/MM, alchemical free energy -- and more
    sampling cannot reach it.**

  - **Potential manuscript use.**
    *Methods* -- the pre-registered geometric scoring criteria, the section-4 convergence
    rule and its per-trajectory verdicts, and the atom-resolved recovery step with its
    frozen instrument. The recovery step must be reported: the analysis as originally
    retained could not express the declared endpoint.
    *Results* -- the occupancy table, the criterion verdict, and the section-4 table.
    *Discussion* -- a **receptor-side, localised** response centred on Arg176, with the
    proton-transfer caveat stated as the limiting condition rather than as a footnote.
    The exploratory rows are labelled exploratory wherever they appear.

  - **Action arising.** The Stage-2 artifacts are frozen and must not be edited in place:
    `UOX_ENDPOINT1_OCCUPANCY_20260920T151920Z.json` (`cac9eca5...`),
    `UOX_ENDPOINT1_CONVERGENCE_ALLSEVEN_20260920T155547Z.json` (`c3682c04...`),
    `UOX_SCIENTIFIC_INTERPRETATION_2026-09-21.md` (`fb8d968c...`),
    `UOX_PUBLICATION_EVIDENCE_PACKAGE_2026-09-21.md` (`12f59b1f...`). Two invalid early
    runs are retained under `stage2_verdicts/INVALID/` and must not be deleted. **W1 and
    the Thr57/Asn254 torsions were NOT MEASURED** -- a recorded storage trade and an
    unfrozen definition respectively -- and must not be substituted by proxy.

  - **Addendum 2026-09-29 — ligand-preparation provenance for manuscript use.** This is an explicit, dated
    amendment made on the owner's authority; the text above stands as written, and **no value, criterion,
    section-4 verdict or interpretive statement in this entry changes**. The two arms are the pre-registered
    states, now defined by their preserved production inputs
    (`experiments/UOX_4N3M/provenance/production_inputs/`):
    - the reference N3 monoanion, SHA256 `3d0290ee…`;
    - the neutral, N3-protonated comparator, SHA256 `ebfe4c60…`, generated by `obabel -p 7.4` under Open
      Babel 3.2.1.

    Per the `EV-UOX-007` addendum, the build the environment files declare (conda-forge `openbabel` 3.1.1,
    self-reporting 3.1.0) returns a distinct +1 species from the same command and input. Therefore:
    - **Methods** must name Open Babel 3.2.1 as the producer of the neutral comparator and cite the preserved
      input.
    - **Limitations** must state that the simulations are reproducible from the preserved inputs, while
      regenerating the neutral input from the pose is not reproducible in the declared environment.
    - No manuscript text may say that the declared or current environment reproduces the conventional arm,
      describe that arm as the +1 species, or say anything about how the +1 species would behave.

    Companion: `uox_campaign_ops/UOX_PUBLICATION_EVIDENCE_PACKAGE_PROVENANCE_ADDENDUM_2026-09-29.md`. The
    frozen package (`12f59b1f…`) and interpretation (`fb8d968c…`) are unedited.

  - **Addendum 2026-09-29 (second) — one χ1 fraction was printed wrongly.** This is an explicit, dated amendment;
    the table row above stands as written. That row prints the Arg176(A) χ1 `trans` fraction as
    "0.11/0.15 -> 0.38/0.54". The source, `UOX_EXPLORATORY_STRUCTURE.json` (SHA256 `3875493a…`), field
    `observable_B_dihedrals.chi1.rotamers_chi1.trans`, stores these values:

    | trajectory | stored | printed | correct |
    |---|---|---|---|
    | ref R1 | 0.10959 | 0.11 | 0.11 |
    | **ref R2** | **0.14478** | **0.15** | **0.14** |
    | conv R1 | 0.38235 | 0.38 | 0.38 |
    | conv R2 | 0.54006 | 0.54 | 0.54 |

    Read **0.11/0.14 -> 0.38/0.54**. The same row's "within-arm spread 4.1 deg" is the conventional arm's R1 vs
    R2 Arg176 χ1 median, 117.14 vs 121.22 deg (`observable_B_dihedrals.chi1.describe.median`). It is correct as
    printed, and is traced here because the row did not name its field.

    **No finding changes.** Arg176 still changes χ1 rotamer in both conventional replicates. No other value,
    criterion, section-4 verdict or interpretive statement is affected. The same slip is in four frozen
    documents: the interpretation (`fb8d968c…`, line 400), the evidence package (`12f59b1f…`, line 113), the
    exploratory results (`f51d31ed…`, line 70) and the manuscript brief (`1a943f92…`, line 34). All four stay
    unedited. Companion: `uox_campaign_ops/UOX_CHI1_ROUNDING_CORRECTION_2026-09-29.md`.

## EV-BENCH-222: Validation F Population B, both arms re-run on current code (N=600)

- **Claim.** When authoritative ligand chemistry is supplied
  (`dock2md build --mode md -l <CCD>`, P-xtal/F0), Dock2MD completes
  **592/600** Population B complexes and refuses 8. **0 of the 592 builds
  carries a stereoisomer other than the CCD's**:
  - DD-242 requires the output geometry to realise every declared
    tetrahedral centre and E/Z bond;
  - a label-independent comparison of every deposit with its CCD definition
    finds no case the gate lets through.

  On the template-anchored `reconstruct-ligand` arm (P-tmpl/F0):
  - 541/600 are chemically faithful (CFS) by the frozen oracle, which is
    541/546 of the identifier-representable inputs;
  - no genuine silent error remains.
- **Commit.** `e28a50b` for both arms, with the same manifest, extraction and
  oracle as `EV-BENCH-220`. Recorded 2026-09-24.
- **P-xtal/F0 (N=600):**
  - **592 build.**
  - **3 stereo refusals:**
    - 7XRU_2CF (C2=C1 E/Z) and 9DP5_IHP (inositol diastereomer): the deposit
      really is another stereoisomer, so each refusal is correct;
    - 8RPO_A1H2C: a declared C=C twisted into the 60–120° band, refused as
      ambiguous by rule.
  - **2 DD-040 metal refusals** (7Z8D_BCL, 8C87_BCL; Mg). The DD-040 gate was
    added on 2026-09-17, after `EV-BENCH-220` ran.
  - **3 receptor-parse failures** (8FC1_ERY, 8FC2_ZIT, 8FC4_ERY). They were
    CRASH in `EV-BENCH-220` too.
  - **Sensitivity.** The label-independent check flags 17 deposits:
    - 2 are genuinely another stereoisomer, and both are refused;
    - 15 differ only at a symmetric phosphate P, which is achiral (DD-217
      invariant 4).
  - **Result:** 0 misses and 0 false inversion refusals. For 0 silent
    errors in 592 builds, the exact (Clopper–Pearson) upper bounds are:
    - **two-sided 95% (the 97.5% one-sided limit): 0.62%**
      (1 − 0.025^(1/592) = 0.6212%);
    - **one-sided 95%: 0.50%** (1 − 0.05^(1/592) = 0.5048%; the rule of
      three gives 0.507%).

    Quote the convention with the number. A reviewer who computes the
    one-sided bound gets 0.50%, and the gap is a convention, not an
    arithmetic error. Both bounds are for *this* definition only: output
    geometry checked, and adjudicated by the label-independent test.
- **P-tmpl/F0 (N=600):**
  - **541 CFS.**
  - **56 non-completions:**
    - 54 legacy-PDB identifier truncations (5-character CCD IDs cut to 3), an
      input-representation failure and not a chemistry result;
    - 2 loud refusals of the genuine deposits (7XRU_2CF, 9DP5_IHP).
  - **3 recorded SCE, all oracle artefacts, so 0 genuine:**
    - 7Y10_PX6 and 8ZAG_POP are phosphate pseudo-centres;
    - 9HKF_PUJ is an "Unspecified" vs "Unknown" bond-stereo label with no
      declared stereo.

    They stay SCE under the frozen taxonomy and are adjudicated here, not
    reclassified.
  - **Result:** 0 genuine silent errors among 544 completions, under the
    same definition. The exact upper bounds are:
    - **two-sided 95%: 0.68%** (0.6758%);
    - **one-sided 95%: 0.55%** (0.5492%).
- **What changed to get here.** The first P-tmpl re-run, at `4f36a53`
  (before the fix), found the `reconstruct-ligand` stereo gate wrong in both
  directions:
  - it silently accepted 9DP5_IHP; all 72 ordered pairs of distinct inositol
    stereoisomers were accepted;
  - it falsely refused 9QZ1_ZNZ, 7Z8D_BCL and 8C87_BCL.

  DD-242 amendment (b) routed that path through the shared rule. Exactly
  those four cases changed, each in agreement with the label-independent
  test. The as-found run is kept in the per-case record.
- **Do not quote:**
  - `EV-BENCH-220`'s "0/600 SCE" or its 95% CI of 0.00–0.61%. That arm
    silently built the other stereoisomer in 2 of its 596 "CFS", and its CFS
    was judged on in-memory tags only;
  - `EV-BENCH-220`'s P-tmpl "537/546", which predates two gate fixes.
- **Evidence:**
  - per-case record: `validation/data/reports/validation_f_population_b_ev_bench_222.json`,
    which holds both arms, the as-found P-tmpl run and every independent
    verdict;
  - instruments: `validation/rerun_population_b_f0_cli.py`,
    `validation/rerun_population_b_ptmpl.py`,
    `validation/check_deposit_stereoisomer.py`;
  - fast suite at `e28a50b`: 4626 passed, 30 skipped.
- **Limits:**
  - Stereo scope is tetrahedral centres and double-bond E/Z only.
  - The label-independent check relies on RDKit canonicalisation.
  - n = 600 from one frozen cohort.
  - F0's classification comes from the CLI exit code and refusal text. The
    harness oracle was not re-run on F0; geometry is guaranteed by DD-242
    and cross-checked independently.
- **Related:** `EV-BENCH-220` (superseded for citation, with a dated
  correction), `EV-BENCH-228`, DD-217, DD-228, DD-242 (amendments a and b),
  DD-040.
- **Correction (2026-10-31): 5 refused and 3 crashed, not 8 refused.** The claim line says Dock2MD "refuses 8". The breakdown above shows 5 refusals (3 stereo, 2 DD-040 metal) and 3 receptor-parse failures, which are crashes (CRASH in `EV-BENCH-220` too). A loud refusal is a feature and a crash is not; pooling them flatters the tool (CLAUDE.md §0.8). Quote the P-xtal/F0 outcome as 592 built, 5 refused, 3 crashed. The 0-of-592 is unaffected.
- **Scope note (2026-10-31, from the Opus review of the readiness report): the 592 are mostly deposits that already matched the CCD.** Population B removed deposits whose stereo disagreed with the CCD before any run, with an independent RDKit/Gemmi pre-screen (disjoint from Dock2MD) in `validation/acquire_and_screen_population_b.py` (module docstring). The 0-of-592 therefore measures the build on deposits that match their CCD definition, plus whatever the gate refuses among the few that do not; it does not measure how often a deposit that disagrees with its CCD is caught. A fresh, frozen Population C with both strata is the design that measures that.


## EV-BENCH-229: Validation G Stage 3 corrected re-run (DD-244, N=120), superseding EV-BENCH-221

- **Claim:** On the frozen 120-system cohort, with the receptor-step altloc defect fixed (DD-244, issue #196) and everything else unchanged, **Dock2MD's CCD-authoritative chemistry (Arm 2) gives an MD-valid ligand in 79/120 systems (65.8%), against 38/120 (31.7%) for conventional Open Babel (Arm 1)**. That is the pre-registered primary endpoint, P_MD = T1 ∧ T2, on the 120. The comparison has **41 rescues and 0 regressions** (McNemar χ² = 39.02, **p = 4.2 × 10⁻¹⁰**, exact conditional OR = ∞, 95% CI [10.6, ∞)). Arm 3, the coordinate-perception control, gives 39/120 (32.5%), and Arm 2 vs Arm 3 is 41 to 1 (p = 1.8 × 10⁻⁹). **Every Arm 1 failure that reached the comparison is a silent chemical error or a timeout, never a loud refusal.** On the 82 systems that reached the comparison, Arm 1 recorded **41 `PARAM_CORRUPT`** (exit 0, chemistry diverging from the CCD), 3 `PARAM_FAIL` and 38 `VALID`. Arm 2 recorded **0 `PARAM_CORRUPT`**, 3 `PARAM_FAIL` and 79 `VALID`.
- **Denominators (freeze §3).** The 120 is primary. The shared-step-evaluable set E, derived mechanically by the frozen rule, has **82 systems, not the ~109 predicted**, because 32 fail crystallographic-ligand extraction. **28 of those 32 are a harness kekulization defect, issue #208, not an input limitation.** On E, P_MD is Arm 2 96.3% (79/82), Arm 1 46.3% (38/82) and Arm 3 47.6% (39/82). The McNemar test is identical to the 120's, because the excluded systems are concordant. The 38 exclusions by frozen cause are:
  - 32 `LIGAND_EXTRACTION` (28 are #208; 4 are "chain name too long for the PDB format");
  - 2 `ALTLOC_PER_RESIDUE`;
  - 2 `TEMPLATE_MATCH`;
  - 1 `HIS_TAUTOMER_TIE`;
  - 1 `UNKNOWN_RESIDUE`.

  The receptor-step fix did what DD-244 predicted: **6 receptor refusals remain, of the 76.**
- **Supplementary P_MD+EM** equals P_MD in every arm (65.8 / 31.7 / 32.5%). Energy minimisation converged on every valid topology.
- **Secondary endpoints, which do not favour Arm 2.**
  - **P_rank went against Arm 2 again, and more strongly: Arm 1 36.7% (44/120) vs Arm 2 30.8% (37/120), 7 to 0 discordant, p = 0.023, below the Bonferroni α of 0.025.** In EV-BENCH-221 it was 17.5% vs 12.5%, p = 0.041. The 7 are systems where Vina's top-ranked pose recovers the crystal pose with Open Babel's ligand but not with the CCD-authoritative one. P_samp leans the same way but is not significant: 50.8% vs 46.7% (8 to 3, p = 0.23). The loss is clearer at ranking than at sampling. This must be stated wherever the primary endpoint is quoted, and read beside the fact that 41 of Arm 1's topologies are chemically wrong.
  - The continuous RMSD shifts (Arm 1 − Arm 2, n = 82): Hodges–Lehmann Δbest −0.010 Å (95% BCa CI −0.045 to 0.002, p = 0.19); Δtop −0.012 Å (−0.074 to −0.0004, p = 0.015). The effect is small and in Arm 1's favour, consistent with P_rank.
- **Per stratum, P_MD on the 120 (Arm 1 → Arm 2):**
  - S1 baseline: 60 → 80%;
  - S2 symmetry: 40 → 60%;
  - S3 stereochemistry: 35 → 60%;
  - **S4 charged: 15 → 85%**;
  - S5 flexible: 25 → 50%;
  - **S6 metal-proximal: 15 → 60%.**

  On E, Arm 2 is 100% in S1, S2, S4 and S6.
- **Sensitivity comparison (freeze §4.4):** *"original run, defective receptor step (DD-244); 40/120 reached the comparison"*. On its 40, EV-BENCH-221 gave Arm 2 92.5% vs Arm 1 37.5%, with 22 rescues, 0 regressions, p = 7.6 × 10⁻⁶, and P_rank 52.5% vs 37.5%, p = 0.041. The direction and the zero-regression pattern are unchanged at twice the evaluable size.
- **Run-to-run reproducibility (§5.1), on the 32 systems in E of both runs:**
  - 26 agree on every compared field (verdict, charge, Tier 2, best and top RMSD).
  - **5 differ in a verdict, and every one of those differences is an ACPYPE 600 s timeout** that fired in one run and not the other, in both directions. So `PARAM_FAIL` in this benchmark partly measures host load, not chemistry. **All 8 `PARAM_FAIL` arm outcomes in the re-run are such timeouts.**
  - 1 (9LYS_308) differs only in Vina RMSDs, consistent with multithreaded Vina not being bit-reproducible under a fixed seed.
- **Arm 1 ligand identity (§5.2):**
  - **As frozen** (SDF with its header lines removed), 0/32 are identical. The difference is an input artefact, not Open Babel: the original run's `crystal_ligand.pdb` carries a `COMPND` record, which Open Babel copies into an SDF property.
  - **A post-hoc, labelled comparison of atoms and bonds only gives 32/32 identical.** This supports, but does not prove, that the original ran the same Open Babel build (3.2.1). EV-BENCH-221's Arm 1 silent-error count is to be quoted with that caveat.
- **Provenance finding about EV-BENCH-221 (issue #208).** The original run's ligand extraction was **not the committed code**. `9336fb7`, committed with its report at 20:52 on 2026-09-17, and the frozen `b21add3` both fail on systems the original extracted. The original's per-system files predate that commit, and they carry the `COMPND` record the committed path never writes. EV-BENCH-221's per-system outcomes are therefore not reproducible from any commit.
- **Execution.** Frozen commit `b21add3` (PR #200). Toolchain pinned before the run, probed after the restart and again after the run: all 47 keys identical, with the worktree clean once the driver's report copy was restored (freeze §2 and §6). The run was started 2026-09-24 19:38 (+06) and killed at the system level at about 23:09 with 70/120 checkpointed. It was restarted 2026-09-26 17:28 from the same frozen worktree and output directory, as §5.4 allows, and ended 20:58 with exit 0. The restart record is `D:/Research_works/Dock2MD/validation_g/stage3_rerun_dd244/RESTARTS.md`: the toolchain diff, and the one interrupted system (9HWT_A1IX4) moved aside and re-executed fresh.
- **Per-arm run times are reconstructed, not measured.** The harness never assigns `execution_time_s` (issue #201), so the report records 0 for all 360. From artifact modification times (arms run sequentially; each arm's time runs from the preceding stage's last write to its own last write), on E:

  | Arm | Median | Mean | Max |
  |---|---|---|---|
  | Arm 1 | 61 s | 125 s | 1250 s |
  | Arm 2 | 62 s | 90 s | 696 s |
  | Arm 3 | 54 s | 115 s | 1373 s |

  These are approximations, including harness overhead between stages.
- **Evidence:**
  - Report: `validation/data/reports/val_g_stage3_rerun_dd244_report.{json,yaml}` (JSON md5 `8bedb069…`).
  - Analysis: `validation/data/reports/val_g_stage3_rerun_dd244_analysis.json`, produced by `validation/analyze_val_g_stage3_rerun_dd244.py`. It implements freeze §3.2, §3.4, §4, §5.1 and §5.2, with statistics from the harness's own `generate_benchmark_summary`.
  - Freeze: `docs/validation/VAL_G_STAGE3_RERUN_FREEZE.md` and `validation/data/manifests/val_g_stage3_rerun_dd244_freeze.json`.
  - Runs, toolchain probes and restart record: `D:/Research_works/Dock2MD/validation_g/stage3_rerun_dd244/`.
- **Potential manuscript use:**
  - The primary result, on the 120 and with its denominator.
  - The 41 silent chemical errors from conventional preparation, all at exit 0.
  - The P_rank result, beside the primary and discussed.

  **Not usable:** EV-BENCH-221's rates; any rate without its denominator; `PARAM_FAIL` as a chemistry outcome; the run times as measurements.
- **Related:** `EV-BENCH-221` (superseded), `DD-244`, `DD-239`, `DD-121`, issues #196, #201, #208, PR #200.
- **Correction (2026-09-27, issue #208 qualification).** The claim above stands where it does not conflict with this correction. **27, not 28, of the 32 ligand-extraction exclusions are the kekulization defect.** The 28th, 9HQZ_FAR, is a DD-242 loud refusal: the deposited geometry leaves a declared double bond ambiguous. That is the chemistry gate working, not a harness defect. The count was corrected by running extraction on all 120 systems with and without the fix (`validation/data/reports/val_g_extraction_208_qualification.json`): 88/88 prior successes unchanged, 27 recovered, 5 still failing (4 chain-name, 1 DD-242). The 82/120 result above is unchanged. The 27 are being re-executed under `docs/validation/VAL_G_STAGE3_RERUN_208_FREEZE.md`, and the combined result will be a new entry.


## EV-BENCH-230: Validation G Stage 3, final result (N=120): the 27 #208 systems re-executed and combined with EV-BENCH-229's 88, superseding EV-BENCH-229

- **Claim:** On the frozen 120-system cohort, **Dock2MD's CCD-authoritative chemistry (Arm 2) gives an MD-valid ligand in 103/120 systems (85.8%), against 49/120 (40.8%) for conventional Open Babel (Arm 1)**. This is the pre-registered primary endpoint, P_MD = T1 ∧ T2, on the 120. The comparison has **54 rescues and 0 regressions** (McNemar χ² = 52.02, **p = 5.5 × 10⁻¹³**; exact conditional OR = ∞, 95% CI [14.1, ∞)). Arm 3, the coordinate-perception control, gives 50/120 (41.7%); Arm 2 vs Arm 3 is 54 to 1 (p = 2.4 × 10⁻¹²). **On the 108 systems that reached the comparison, Arm 1 produced 56 silent chemical errors, all at exit 0**: 54 formal-charge and 2 bond-order divergences from the CCD definition. Arm 2 produced **1**, and that one is an oracle artefact (see below). This is the final Stage 3 result. It supersedes `EV-BENCH-229` (82/120), which stands as written and is not edited.
- **How it was produced.** Freeze: `docs/validation/VAL_G_STAGE3_RERUN_208_FREEZE.md` (merged in #210 before execution).
  - The #208 kekulization fix was qualified on all 120 systems: 88/88 prior extractions unchanged, 27 recovered.
  - The 88 unaffected DD-244 system directories were copied into a new output directory and verified by sha256. The harness reloaded them through its resume path.
  - It executed only the 27 targets and the 5 expected extraction failures, then wrote the combined report from one invocation.
  - After the run, no seeded file had been modified, all 88 hashes still matched, and all 27 targets had records.
  - The toolchain probe was identical before and after the run, and identical to DD-244's pins except for the intended harness change.
  - The run started 2026-09-27 00:31 (+06) at load 1.44, with no other heavy job, and ended 03:34 with exit 0 and no restart.
- **Denominators.** The 120 is primary. **E = 108** (predicted 109; the rule decides). 9HOG_U5P now extracts but fails the shared receptor step on a HIS tautomer tie. On E, P_MD is Arm 2 95.4% (103/108), Arm 1 45.4% (49/108) and Arm 3 46.3% (50/108). The McNemar result is identical to the 120's. The 12 exclusions by frozen cause:
  - 5 `LIGAND_EXTRACTION`: 4 legacy chain-name failures, plus 9HQZ_FAR, a DD-242 loud refusal;
  - 2 `ALTLOC_PER_RESIDUE`;
  - 2 `HIS_TAUTOMER_TIE`;
  - 2 `TEMPLATE_MATCH`;
  - 1 `UNKNOWN_RESIDUE`.

  None of the 12 is now a known harness defect.
- **Arm 2's single `PARAM_CORRUPT` is an oracle artefact, not a Dock2MD error, and it is still counted.** The system is 8GZV_GDP: "tetrahedral chiral inversion at reference atom 5". Atom 5 is GDP's α-phosphorus, bonded to four oxygens. That is the phosphate pseudo-stereo class `EV-BENCH-228` identified, where the configuration depends only on which terminal oxygen carries the double bond. The original run recorded the same flag. It stays in the frozen endpoint as recorded, and the note is descriptive, not a re-score. **None of Arm 1's or Arm 3's silent errors are of this class.**
- **`PARAM_FAIL` is host load, not chemistry.** All 10 `PARAM_FAIL` outcomes (Arm 1: 3, Arm 2: 4, Arm 3: 3) are ACPYPE 600 s timeouts. Every run-to-run verdict difference against the original run is a timeout as well (see below).
- **Supplementary P_MD+EM** equals P_MD in every arm. Energy minimisation converged on every valid topology.
- **Secondary endpoints.**
  - **P_rank still favours Arm 1, and in this final run it is not significant at the pre-set α.** Arm 1 49.2% (59/120) vs Arm 2 43.3% (52/120), 8 to 1 discordant, p = 0.046, which is above the Bonferroni α of 0.025. It was below α in `EV-BENCH-229` (p = 0.023), and p = 0.041 in `EV-BENCH-221`. The direction has been the same in all three runs. It must be reported beside the primary endpoint as a consistent, small ranking disadvantage of the CCD-authoritative ligand under Vina scoring, now not significant at the pre-set α. It must not be described as resolved.
  - P_samp: 65.8% vs 61.7% (10 to 5, p = 0.30).
  - Continuous RMSD shifts (Arm 1 − Arm 2, n = 108): Hodges–Lehmann Δbest −0.008 Å (95% BCa CI −0.041 to 0.005, p = 0.26); Δtop −0.008 Å (−0.037 to 0.000, p = 0.037). The shifts are small and lean towards Arm 1.
- **Per stratum, P_MD on the 120 (Arm 1 → Arm 2):**
  - S1 baseline: 80 → 100%;
  - S2 symmetry: 65 → 100%;
  - S3 stereochemistry: 35 → 70%;
  - **S4 charged: 15 → 90%**;
  - S5 flexible: 35 → 75%;
  - **S6 metal-proximal: 15 → 80%.**
- **The 27 re-executed systems:**
  - Arm 2: 24 `VALID`, 1 `PARAM_CORRUPT` (the 8GZV artefact), 1 `PARAM_FAIL` (a timeout), 1 `TOOL_LIMIT` (9HOG receptor).
  - Arm 1: 11 `VALID`, 15 `PARAM_CORRUPT`, 1 `TOOL_LIMIT`.
- **Sensitivity comparison (DD-244 freeze §4.4):** *"original run, defective receptor step (DD-244); 40/120 reached the comparison"*. On that subset, 92.5% vs 37.5%, with 22 rescues and 0 regressions. The direction and the zero-regression pattern held at 40, 82 and 108 evaluable systems.
- **Run-to-run reproducibility (§5.1)**, on the 39 systems in E of both this run and EV-BENCH-221:
  - 32 agree on every compared field.
  - 6 differ in a verdict, and **every such difference is an ACPYPE timeout** that fired in one run only.
  - 1 (9LYS_308) differs only in Vina RMSDs.
- **Arm 1 ligand identity (§5.2):**
  - As frozen, 0/39 are identical, because of the original's `COMPND` input record (`EV-BENCH-229`).
  - On atoms and bonds only (post hoc, labelled), **39/39 are identical**.
- **Per-arm times are reconstructed, not measured** (#201; method as in `EV-BENCH-229`), on E:

  | Arm | Median | Mean | Max |
  |---|---|---|---|
  | Arm 1 | 66 s | 131 s | 1250 s |
  | Arm 2 | 67 s | 109 s | 862 s |
  | Arm 3 | 59 s | 115 s | 1373 s |

  The 88 seeded systems keep their DD-244 modification times.
- **Evidence:**
  - Report: `validation/data/reports/val_g_stage3_rerun_208_report.{json,yaml}` (JSON md5 `444bbba9…`).
  - Analysis: `validation/data/reports/val_g_stage3_rerun_208_analysis.json`, produced by `validation/analyze_val_g_stage3_rerun_dd244.py`, unchanged.
  - Freeze and seeding hashes: `validation/data/manifests/val_g_stage3_rerun_208_freeze.json`.
  - Qualification: `validation/data/reports/val_g_extraction_208_qualification.json`.
  - Runs and probes: `D:/Research_works/Dock2MD/validation_g/stage3_rerun_208/`.
- **Potential manuscript use:**
  - The primary result, with its denominator: 103/120 vs 49/120, 54 to 0.
  - Conventional preparation's 56 silent errors at exit 0, and their kinds.
  - The P_rank direction, reported and discussed.
  - Arm 2's single flag, disclosed as an oracle artefact.

  **Not usable:** `EV-BENCH-221`'s or `EV-BENCH-229`'s rates as the Stage 3 result; `PARAM_FAIL` as a chemistry outcome; the run times as measurements.
- **Related:** `EV-BENCH-229` (superseded), `EV-BENCH-221`, `EV-BENCH-228` (the phosphate pseudo-stereo class), `DD-244`, `DD-242`, `DD-239`, issues #196, #201, #208, PRs #200, #209, #210.
- **Correction (2026-09-27): P_rank *is* significant at its pre-set α.** The Secondary endpoints paragraph above says P_rank (p = 0.046) is "not significant at the pre-set α … above the Bonferroni α of 0.025". That is wrong. `BENCHMARK_DESIGN.md` §13 sets a two-tailed α = 0.05 decision rule for the categorical endpoints (primary and secondary). The Bonferroni α_adj = 0.025 applies only across the primary endpoint's two comparisons (Arm 2 vs Arm 1, Arm 2 vs Arm 3). The frozen report agrees: it marks P_rank `significant: true` at p = 0.046, and Δtop RMSD (p = 0.037) as well.
  - **Corrected reading:** Arm 2's ranking disadvantage under Vina scoring is **significant at α = 0.05 in all three runs**: p = 0.041 (`EV-BENCH-221`), 0.023 (`EV-BENCH-229`) and 0.046 (this entry). It is small (8 to 1 discordant, 59 vs 52 of 120) and consistent. It must be reported beside the primary endpoint as a real finding, never as "not significant" or "resolved".
  - **EV-BENCH-229:** its framing ("below the Bonferroni α of 0.025") applied the same misplaced threshold. Its conclusion, significant, holds at α = 0.05.
  - **Not affected:** the primary result (p = 5.5 × 10⁻¹³) survives either threshold.
- **Correction (2026-09-27): say "pre-specified", not "pre-registered".** The Claim line above calls P_MD "the pre-registered primary endpoint", and `EV-BENCH-221` and `EV-BENCH-229` use the same word. "Pre-registered" requires a public, timestamped record made before the data. The repository is private, so no such record exists. The design was nonetheless fixed before the data, on the commit record:
  - P_MD was defined in `97ea9d7`, 2026-09-15 23:03 (+06), `BENCHMARK_DESIGN.md` §13.5.1.
  - The cohort was frozen in `f8ee68a`, 2026-09-16 02:59, and re-frozen by DD-237 in `9be255e` at 22:45.
  - The first Stage 3 execution was committed in `9336fb7`, 2026-09-17 20:52 (DD-239).
  - This re-run's freeze was merged in #210 before the run started at 00:31.

  Precedence rests on local commit times, which are not independently timestamped. The result itself is unaffected. DD-237's title and the Stage 3 sections of `BENCHMARK_DESIGN.md` §13 keep the older word as historical record. Take the manuscript wording from `PUBLICATION_SCOPE.md`.
- **Addendum (2026-09-29): Arm 1 ran on the undeclared Open Babel 3.2.1.** This is a dated amendment, found by the 2026-09-29 audit of evidence produced while the canonical `dock2md` env carried the undeclared PyPI `openbabel` 3.2.1 wheel (dist-info dated 2026-08-02; DD-245, DN-014). In that env `bin/obabel` is the wheel's Python entry point and reports `Open Babel 3.2.1 -- Jul 11 2026`, so the binary itself, not only the plugins, was 3.2.1. The declared build (conda-forge `openbabel` 3.1.1, self-reporting 3.1.0) is what CI's `dock2md-ci` env carries.
  - `validation/data/manifests/val_g_stage3_rerun_208_freeze.json` and `val_g_stage3_rerun_dd244_freeze.json`
    pin the `obabel` used by Arm 1 (`obabel -ipdb -p 7.4`) to that wheel (`3.2.1`, `pypi_0`). This entry names
    no build.
  - **The result is plausibly build-dependent.** `EV-BENCH-231` attributes Arm 1's deficit to pH 7.4
    ionisation (`-p 7.4`). The `EV-UOX-007` addendum shows that `-p 7.4` on one input returns a neutral species
    under 3.2.1 and a +1 species under the declared 3.1.1. How many of Arm 1's 56 silent errors would change
    under 3.1.1 is **unknown**. No re-run has been done.
  - **Therefore:** cite Arm 1 as "Open Babel 3.2.1 (`-p 7.4`)", never as generic "Open Babel". Arm 2 (Dock2MD)
    does not use Open Babel for ligand chemistry, and the primary comparison's direction is not in question
    here.
  - **Decided (owner, 2026-09-29): no Stage 3 re-run.** This frozen, publication-facing study is not touched.
    The possible bias plausibly runs *against* the comparator's favour. In `EV-UOX-007`, the declared build
    ionises where 3.2.1 does not, and Arm 1's errors are ionisation that disagrees with net-neutral CCD
    references. A build that ionises more would lower Arm 1's 40.8 %, which makes the frozen figure plausibly
    the Arm-1-favourable end. That inference rests on one ligand, so it will be **measured**: DN-014's
    pre-specified cohort **C4** runs Arm 1's exact `obabel -ipdb -p 7.4` over its 120 `crystal_ligand.pdb`
    inputs under both builds, and gives the net-charge-vs-CCD discordance count that the 56 errors rest on.
    Its result is this entry's sensitivity figure, recorded as a later dated addendum. No Stage 3 number
    changes.
  - **Scope of the exposure.** `docs/PUBLICATION_SCOPE.md` already names Open Babel 3.2.1 for Arm 1 (§2 claim
    row) and in both Validation G code-provenance rows (§2a). The unlabelled build was only in `BENCHMARK_DESIGN.md`
    §10.14 (now labelled) and the `EV-BENCH-216` body (corrected above).

- **Sensitivity addendum (2026-09-29): Arm 1 is build-invariant on this cohort. Measured by DN-014's
  pre-specified cohort C4 (`EV-BENCH-232`).** Arm 1's exact command (`obabel -ipdb <in> -osdf -O <out> -p 7.4`)
  was run on its 115 extracted `crystal_ligand.pdb` inputs (the same files, SHA256-verified) under both
  builds: conda-forge 3.1.1 (the declared build, self-reporting 3.1.0) and conda-forge 3.2.1.
  - **The two builds assign the same net charge on all 115 inputs** (0 disagreements; no crashes).
  - Net charge differs from the CCD reference in **51 of the 108** `EV-BENCH-231`-evaluable systems under
    **both** builds (56 of all 115). That reproduces `EV-BENCH-231`'s recorded 51 / 108 for 3.2.1.
  - **So Arm 1's formal-charge disagreement with the neutral CCD references, which the 54 formal-charge
    "silent errors" rest on, does not depend on which Open Babel build ran.** The `EV-UOX-007` divergence (one
    ligand, AZA) did not recur on any of these 115 inputs. The frozen Stage 3 numbers stand, and quoting them
    as Open Babel 3.2.1 results remains accurate.
  - Per-system record: `validation/data/reports/dn014_c4_arm1_p74_build_sensitivity.json`.

## EV-BENCH-231: Validation G template-aware comparator (N=108): Dock2MD's CCD pathway is indistinguishable from the RDKit template recipe and from Open Babel `-h`; EV-BENCH-230's Arm 1 deficit is a protonation-model difference from a neutral CCD reference

**Addendum 2026-11-07 (DD-459):** read "equivalent" in this entry (reading and claim lines) as "no difference detected"; no equivalence margin was set.

- **Claim.** On `EV-BENCH-230`'s byte-identical inputs (E = 108), neither pre-specified primary contrast differs significantly on the primary endpoint P_MD = T1 ∧ T2.
  - **Dock2MD (Arm 2): 92/108.** **RDKit `AssignBondOrdersFromTemplate` (Arm 4): 93/108.** Discordant 4 : 5, McNemar χ² = 0.00, **p = 1.00**.
  - **Open Babel `-h` at 3.2.1 (Arm 5): 95/108.** Arm 2 vs Arm 5 discordant 3 : 6, χ² = 0.44, **p = 0.50**.
  - Both were tested at the pre-set Bonferroni α of 0.025.
  - Under the freeze's pre-specified reading (§5, "not significant"), Dock2MD's CCD pathway is **equivalent in MD validity to the practitioner template recipe**. Its advantage in `EV-BENCH-230` is the use of the template, which Dock2MD automates, checks and refuses on. It is not an advantage over template-aware preparation.
- **How it was produced.**
  - Freeze: `docs/validation/VAL_G_TEMPLATE_COMPARATOR_FREEZE.md` and `val_g_template_comparator_freeze.json`, merged in #218 (`6555061`) before any cohort system ran.
  - The run executed from a detached worktree at `6555061`, from 2026-09-27 10:16 to 2026-09-28 03:45 (+06), and exited 0.
  - The driver verified the pinned file hashes and Open Babel 3.2.1 before starting.
  - The toolchain probe (`val_g_template_comparator_toolchain_{prerun,postrun}.json`) was identical before and after, apart from the timestamp. It also matched `EV-BENCH-230`'s probe in every tool path, version and sha256.
  - Arm 2 was re-executed in the same invocation, through the unchanged `_dispatch_arm2`.
- **Every primary discordance except one is an ACPYPE timeout.**
  - The host was heavily loaded during the run: CI plus another session's conda builds, load average up to 12. That produced 600 s ACPYPE timeouts: 15 in Arm 2, 14 in Arm 4 and 10 in Arm 5. Every `PARAM_FAIL` in every arm is a timeout.
  - All 9 Arm 2 / Arm 4 discordances are timeouts. 8 of the 9 Arm 2 / Arm 5 discordances are timeouts. The ninth is 9GM4_A1IM0, a genuine Arm 5 silent error.
  - *Post hoc, labelled:* on the pairs where neither arm timed out, Arm 2 and Arm 4 agree on all 89 systems (0 : 0). Arm 2 vs Arm 5 is 1 : 0 on 91.
  - Timeouts are recorded as they fell and are not re-scored (freeze §4).
- **Silent chemical errors (key secondary, descriptive).** The genuine counts, excluding the known artefact below, are Arm 2 **0**, Arm 4 **0** and Arm 5 **2**.
  - **Artefact present in all three arms:** 8GZV_GDP, the phosphate pseudo-stereo oracle artefact (`EV-BENCH-228` class).
  - **Arm 5's two genuine errors:** 9HVX_A1IYF and 9GM4_A1IM0, both "bond orders diverge from CCD ground truth", produced at exit 0.
- **Secondary.**
  - P_rank: Arm 2 52, Arm 4 55, Arm 5 55. Arm 2 vs Arm 4 is 0 : 3, p = 0.25; Arm 2 vs Arm 5 is 1 : 4, p = 0.37. Neither is significant at α = 0.05.
  - The ranking disadvantage `EV-BENCH-230` found for Arm 2 against Arm 1 therefore does not appear against CCD-chemistry comparators, although the direction here also slightly favours them.
  - P_samp: 74 / 78 / 74.
  - Arm 4's heavy-atom coordinates equal the crystal's (max delta 0.0 Å).
- **Arm 2 reproducibility against `EV-BENCH-230`:** 97/108 systems agree on status. All 11 differences are `VALID` → ACPYPE timeout.
- **Per stratum, P_MD (Arm 2 / Arm 4 / Arm 5, n):**
  - S1: 18/20/19 (20)
  - S2: 18/20/19 (20)
  - S3: 13/14/14 (16)
  - S4: 17/16/16 (18)
  - S5: 10/8/12 (17)
  - S6: 16/15/15 (17)

  The differences track the timeouts.
- **Finding for `EV-BENCH-230`: the oracle's reference charge state is the neutral CCD form, and Arm 1's "formal-charge silent errors" are pH 7.4 ionisation.**
  - The Tier 2 oracle (`evaluate_tier2_fidelity`) requires per-atom formal charges equal to the CCD ideal definition.
  - **107 of the 108 CCD references are net-neutral**, including every system in the S4 "charged" stratum. The one exception is 8K5J_AVJ, +1.
  - Arm 1 (`obabel -ipdb -p 7.4`) assigns physiological ionisation. Its net charge differs from the CCD's in 51/108 systems.
  - Arm 5 (`-h`, the same Open Babel build and the same input file) matches the CCD net charge in 108/108 and reaches 95/108.
  - The shared input `crystal_ligand.pdb` is written by RDKit from the CCD-transferred molecule. Its CONECT records encode bond multiplicity (for example 12 repeated pairs in 7I8M_A1B0B), and four of the 108 inputs also carry a formal-charge column.
  - Open Babel uses that multiplicity. *Post hoc, labelled, 3 systems:* with the repeated CONECT entries collapsed to single bonds, `obabel -h` perceives a different structure for 7I8M_A1B0B (an imine/quinoid form in place of the indazole), and the same structure for 9GTL_A1IO9 and 22TN_A1E4Q.
  - Consequently:
    - `EV-BENCH-230`'s "56 silent chemical errors in Arm 1 (54 formal charge, 2 bond order)" measures **disagreement with the neutral CCD protonation state under a pH 7.4 model**, not wrong chemistry perceived from coordinates.
    - Arms 1, 3 and 5 were **not** purely coordinate-based, as `PUBLICATION_SCOPE.md` states: their input file carried the CCD's bond multiplicity, and Open Babel used it.
    - For MD at pH 7.4, an ionised carboxylate or amine is arguably the more physical state. Whether the neutral CCD form or the pH 7.4 form is "correct" is a modelling choice the benchmark fixed by construction, and it must be stated wherever `EV-BENCH-230`'s Arm 1 numbers are quoted.
  - This is recorded here as a new finding. `EV-BENCH-230` stands as written; its scope row is amended in the same PR.
- **Evidence:**
  - `validation/data/reports/val_g_template_comparator_report.json` (md5 `206e473b…`)
  - `validation/data/reports/val_g_template_comparator_toolchain_{prerun,postrun}.json`
  - Per-system arm outputs under `D:/Research_works/Dock2MD/validation_g/template_comparator/runs/`
- **Potential manuscript use:**
  - "Equivalent in MD validity to a template-aware practitioner recipe (92 vs 93 of 108, p = 1.0), with no genuine silent error in either". The value is automation, checking and refusal, not superiority.
  - Open Babel `-h` on a bond-order-bearing PDB: 95/108, with 2 genuine silent bond-order errors.
  - **Not usable:** any claim that Dock2MD beats template-aware preparation; `EV-BENCH-230`'s Arm 1 silent-error count without the neutral-CCD and pH 7.4 boundary; P_MD differences between these arms as chemistry, since they are timeouts.
- **Related:** `EV-BENCH-230`, `EV-BENCH-228`, `EV-BENCH-216`, `EV-UOX-007`, `DD-244`, `DD-242`, PR #218, issue #219.

- **Addendum (2026-09-29): Arm 5's "3.2.1" was the undeclared build.** This is a dated amendment, found by the 2026-09-29 audit of evidence produced while the canonical `dock2md` env carried the undeclared PyPI `openbabel` 3.2.1 wheel (dist-info dated 2026-08-02; DD-245, DN-014). In that env `bin/obabel` is the wheel's Python entry point and reports `Open Babel 3.2.1 -- Jul 11 2026`, so the binary itself, not only the plugins, was 3.2.1. The declared build (conda-forge `openbabel` 3.1.1, self-reporting 3.1.0) is what CI's `dock2md-ci` env carries.
  - `validation/data/reports/val_g_template_comparator_toolchain_prerun.json` pins Arm 5's `obabel` to the
    wheel's entry point (sha256 `0f23a7d0…`, `3.2.1`). The entry names 3.2.1 correctly but does not say it is
    not the declared build.
  - Build dependence of the `-h` result is **unknown**. It includes the two genuine bond-order errors (9HVX,
    9GM4), which have not been tested on 3.1.1. The same applies to this entry's reading of `EV-BENCH-230`'s
    Arm 1 deficit (see the `EV-BENCH-230` addendum). No result is changed.

- **Addendum (2026-09-29): Arm 5 is build-invariant on this cohort (`EV-BENCH-232`).** DN-014's surface S1
  ran `obabel <in>.pdb -O <out>.sdf -h`, the same conversion as Arm 5's `obabel -ipdb <in> -osdf -O <out> -h`.
  It used the same 115 `stage3_rerun_208` `crystal_ligand.pdb` files this entry's comparator read
  (`source_runs`), SHA256-verified, under the declared 3.1.1 and under 3.2.1. **0 of 115 differ** in any heavy
  atom's element, formal charge or hydrogen count, in net charge, or in bond orders. The build dependence
  recorded above as unknown is therefore measured: none on this cohort. That includes the two genuine
  bond-order errors (9HVX, 9GM4), which the declared build reproduces.

## EV-BENCH-232: Open Babel 3.2.1 is not equivalent to the declared 3.1.1 for Dock2MD's own Open Babel outputs (DN-014 option a, pre-specified)

- **Claim.** Under DN-014's pre-specified plan, conda-forge Open Babel 3.2.1 is **not equivalent** to the
  declared conda-forge 3.1.1 (self-reporting 3.1.0) for the outputs Dock2MD produces through Open Babel.
  - The plan was signed off in `72a00a7` with its input manifest; the amendment made before S4 ran is
    `866659a`.
  - Criteria 1 and 4 fail; criteria 2 and 3 pass.
  - **The declared pin stays at 3.1.1.** Python 3.13 / Colab, where only 3.2.1 installs, remain
    declared-DIFFERS platforms (DD-280).
- **Validity.**
  - The positive control reproduced (`EV-UOX-007`'s AZA with `-p 7.4`: 3.1.1 gives +1 with 13 atoms, 3.2.1
    gives neutral with 14 atoms).
  - Both builds self-reported the expected version, and every input SHA256 matched.
  - Both builds were deterministic: re-runs of 87 S1 inputs and of 202 S4 frames matched each build's own
    first output exactly.
  - Both environments are fresh conda-forge envs with Python 3.12.14, `rdkit` 2025.09.5 and `plip` 3.0.0,
    differing only in `openbabel` (`3.1.1=py312hbfe4552_9` vs `3.2.1=py312hfeebd6e_1`) and the transitive
    libraries each build pulls in.
  - Determinism was verified by comparing output **bodies** with the molfile program/timestamp line
    excluded (`check_determinism.py`), **not** by hashing. Re-verified against the retained artifacts: of
    87 re-run inputs per build, 87/87 differ byte-for-byte and 87/87 differ *only* in that line, under both
    `dn014-bdecl` and `dn014-bcand`. A byte-hash audit of `results/<build>/S1/*.sdf` against
    `results/determinism/<build>/*.sdf` therefore reports 87/87 spurious differences — hashes must not be
    used to audit S1 determinism.
  - S4's determinism claim (202 frames) has **no retained per-run artifact**:
    `check_plip_determinism.py` compares in memory and prints only. Its evidence is the committed script
    plus the retained first-run `plip_results.json` per build. A live re-check is bounded: `conda create`
    from the committed input manifest, then re-run that script.
  - `check_plip_determinism.py` was amended on 2026-09-29 to persist its per-frame result set and JSON
    under `results/determinism/<build>/`. The amendment postdates the 2026-09-29 run and does not
    retroactively create artifacts for it; it applies to future determinism checks.
  - **Addendum (2026-09-30): S4 determinism re-checked with retained artifacts.** Both environments were
    rebuilt with `conda create --file` from the committed `envs/*.explicit.txt`; the `obabel` and
    `libopenbabel.so` SHA256 of both builds are identical to the 2026-09-29 records. The patched
    `check_plip_determinism.py` then re-ran the same 202 frames (VAL-005 and VAL-006) under each build:
    `rechecked` 202 and `differs_from_own_first_run` [] for both, all 202 frames `ok`, and each build's
    re-run set is byte-identical to its retained first-run `plip_results.json` subset. This is a **repeat**
    of the check, not an artifact of the original run: it shows the 2026-09-29 first-run outputs are
    reproducible, and it does not retroactively document that run. Artifacts are under
    `results/determinism/<build>/plip_s4/` and hashed in the raw-evidence manifest's
    `supplementary_2026_09_30_s4_plip_determinism` section. Path handling in
    `check_plip_determinism.py` was also changed to resolve from `__file__`, because the committed
    hardcoded canonical-checkout paths did not exist and the script could not be run from any other
    checkout; comparison semantics are unchanged.
- **Results.**

  | surface | measured | criterion | verdict |
  |---|---|---|---|
  | S1: PDB-ligand perception, `obabel <pdb> -O <sdf> -h` (N = 627) | **67 discordant (10.7 %)**, CP 95 % upper 13.4 %; 0 crashes | ≤ 1 % and upper ≤ 3 % | **fail** |
  | S2 / S3: MOL2 split, rDock conversions (N = 6 outputs) | 6 concordant | 0 discordant | pass |
  | S4: PLIP on 8 crystal complexes | 8 / 8 identical interaction sets; 0 corpus known-contact flips | ≥ 99 % identical, 0 flips | pass |
  | S4: PLIP on 9 × 101 MD frames | max per-contact occupancy difference **0.129** | ≤ 0.02 | **fail** |
  | C4: Arm 1 `-p 7.4` (N = 115, descriptive) | 0 net-charge disagreements; 51 / 108 vs CCD under both | — | — |

  - **S1 discordances are confined to coordinate-only inputs.** All 67 are Validation F Population A's
    `_coord_only.pdb` files, which have no CONECT records, so bond orders come from geometry alone.
    - 42 differ in both hydrogen placement and bond orders, 17 in hydrogens only, and 8 in bond orders only
      (tautomer and bond-order perception).
    - The 115 Validation G `crystal_ligand.pdb` inputs, which carry CONECT bond multiplicity, are 0 / 115.
  - **S4 frame differences are confined to two of nine systems.**
    - VAL-005 (1CIL, zinc site): His94, His96 and His119 hydrogen bonds to the ligand appear in 0.030, 0.129
      and 0.069 of frames under 3.1.1, and 0 under 3.2.1.
    - VAL-006 (1HXW): Asp29 0.812 vs 0.881, and Asp30 0.950 vs 0.980.
    - VAL-004 is within tolerance (0.0099). VAL-002, 003, 010, 012, 013 and 015 are at 0.
- **Consequences.**
  - `EV-BENCH-230` Arm 1 and `EV-BENCH-231` Arm 5 are build-invariant on their cohort (addenda above).
  - DD-151's 3.2.1 PLIP secondary endpoints now carry a quantified caveat: VAL-002, 010 and 013 are
    identical, VAL-004 is within 0.01, and VAL-005's zinc-site histidine contacts differ by up to 0.129.
  - Coordinate-only ligand perception (S1 on a PDB with no CONECT) is the surface that differs, and results
    produced that way under 3.2.1 should not be assumed equal to the declared build's.
- **Limitations.**
  - The C3b frames are the 2026-08-05 analyzer's own outputs. They predate DD-238's chain restoration (single
    chain `X`) and DD-223's clustering, so absolute contact counts are not a statement about current `main`.
    Both builds received byte-identical frames.
  - Criterion 4's second clause was not evaluable, because `corpus.yaml` defines no presence threshold
    (`866659a`).
- **Evidence.**
  - `validation/data/reports/dn014_option_a_obabel_comparison.json`, `dn014_option_a_plip_comparison.json`
    and `dn014_c4_arm1_p74_build_sensitivity.json`.
  - Manifests: `validation/data/manifests/dn014_option_a_input_manifest.json` and
    `dn014_option_a_c3b_frames.json`.
  - Harness: `validation/dn014_option_a/`.
  - Raw per-build outputs and environment records: `D:/Research_works/Dock2MD/dn014_option_a/`.
  - Verifiability of the raw tree: `validation/data/manifests/dn014_option_a_raw_evidence_manifest.json`
    (path, size and SHA256 of all 1,689 files; the 627 S1 and 87 determinism `.sdf` per build are rolled up
    into one digest per directory, computed over **root-relative** paths, tab-separated, newline-terminated; see
    `rollup_method` in the manifest). The tree is single-copy and outside version control.
- **Related:** DN-014, DD-280, DD-245, DD-221, `EV-UOX-007`, `EV-BENCH-230`, `EV-BENCH-231`, `EV-BENCH-216`.


## EV-BENCH-233: OpenMM against GROMACS, five replicas each on VAL-002 and VAL-004: indistinguishable within replica noise on protein, ligand and contact metrics; VAL-006 and the 10 ns run verified through `md run`

- **Date:** 2026-10-03. **Source tree:** `origin/main` 50ebad1 (DD-306, DD-308, DD-315 present). **Hardware:** one NVIDIA L4 (OpenMM,
  CUDA); the GROMACS side is the existing 1 ns v1 corpus runs, none re-run.
- **What was run.** OpenMM, shipped templates, 1 ns production, seeds 42 to 46 (`md_replicas`, declared + k - 1): VAL-002 (3HTB + JZ4,
  GAFF2) x5 and VAL-004 (1RA2 + FOL) x5. Also VAL-006 x1 and VAL-004 at 10 ns x1, and a 2 ns VAL-004 run killed at about 366 ps and resumed.
- **Comparison set.** GROMACS: VAL-002 five existing v1 runs, VAL-004 five. Statistic: second-half per-replica mean, Welch t and
  Mann-Whitney U, n = 5 vs 5.
- **Result.**
  - **Protein and ligand motion.** No metric differs at p < 0.05. VAL-002 RMSD 0.093 vs 0.084 nm (d 1.0, p 0.16), Rg 0.2332 vs 0.2328,
    ligand COM displacement 0.056 vs 0.057. VAL-004 RMSD 0.108 vs 0.111, Rg 0.493 vs 0.476 nm (d 1.07, p 0.13), ligand COM 0.150 vs 0.121.
  - **Ligand pose RMSD** (backbone superposition, ligand measured, both engines from t = 10 ps): VAL-002 0.1245 vs 0.1276 nm (p 0.82); VAL-004
    0.233 vs 0.199 nm (p 0.53). VAL-004 replica means span 0.13 to 0.35 (OpenMM) and 0.10 to 0.27 nm (GROMACS).
  - **Profiles.** Cross-engine similarity lies inside within-engine similarity: RMSF profile r, contact-occupancy r and persistent-contact
    Jaccard differ by -0.04 to +0.02 between cross and within (p 0.18 to 0.99).
  - **VAL-006 through `md run`** (confirms DD-306, DD-308, DD-315 end to end): second-half RMSD 0.101 nm (GROMACS 0.103), Rg 0.602 (0.602),
    ligand COM displacement 0.082 (0.086).
  - **VAL-004 10 ns, OpenMM only** (no GROMACS 10 ns reference): RMSD plateaus 0.15 to 0.17 nm, Rg flat 0.47 to 0.50, ligand COM drifts to 0.3 to 0.4 nm.
  - **Resume probe.** Prepared system reused (md5 identical, DD-306); production DCD 200 frames, strictly increasing, no duplicates;
    `production.state.csv` duplicated rows 361 to 366 ps (see DD-318).
- **Limitations.**
  - n = 5 per arm detects only differences of about one pooled SD or more. The largest effects (VAL-002 RMSD, VAL-004 Rg) are about 1 SD and
    are not significant. This is consistency, not equivalence.
  - Two systems. VAL-003, VAL-007, VAL-012, VAL-013, VAL-014 and VAL-015 have one replica per engine and are unscored.
  - Protocols differ (Langevin vs v-rescale, fixed 1.0 nm cutoff vs force-field-owned, constraints). One hardware per engine.
  - OpenMM's DCD has no t = 0 frame; its RMSD CSVs reference its first frame (10 ps), GROMACS' reference is t = 0.
  - Contact occupancy on VAL-004 varies a lot within each engine (replica-pair r from -0.01 to 0.98), so only replica sets can compare it.
  - Before DD-315, a single-chain complex's ligand could be imaged across the box (VAL-015, VAL-007), and the first benchmark's ligand
    columns were never computed, so the earlier "8 of 9 pairs agree" held for protein metrics only.
  - The two arms' replicas are built differently, so within-engine variance does not hold the same components. Each OpenMM arm shares one preparation (one solvation and ion
    placement, one ligand parameterization) and varies only the dynamics. The GROMACS VAL-004 arm is five separate preparations; the GROMACS VAL-002 arm is three replicas sharing one
    preparation plus two separate runs. `genion` places ions randomly (DD-324), so GROMACS variance includes preparation variance and OpenMM's does not. This bears on the cross-versus-within
    profile comparison and on the replica-CV noise unit used for the single-run systems, in a direction not determined here.
- **Evidence.** `experiments/OPENMM_CAMPAIGN_2026-10/` on D: (`FINDINGS.md`, `benchmark_v3_replicas.py`, `benchmark_v4_profiles.py`,
  `benchmark_v5_ligand_rmsd.py`, `benchmark_v6_ensemble.py`, `benchmark_v7_interpretation.py`, `plot_batch2.py`, `results_batch2/`). Raw outputs, 2.4 GB, sha256
  `944be3cd8aed4e6e4733913bf6fa571aa1a526e4777ed8c8532d5e3e46e0bcbc`, in the secondary Drive archive `Dock2MD_OpenMM_campaign_2026-10-03/batch2/out2.tgz`.
  Single-copy outside version control.
- **Addendum (2026-10-03, same data, further analysis).**
  - **Ensemble parity** (second half of production, n = 5 vs 5). Potential energy divided by box volume agrees to about 0.1 percent (VAL-002 -1311.3 vs -1311.5, VAL-004 -1308.7
    vs -1307.6 kJ/mol per nm3); that quantity is dominated by water, so it shows the water model and ensemble agree and says little about protein or ligand energetics. Temperature:
    OpenMM 300.32 and 300.37 K, GROMACS 300.03 and 299.96 K (target 300; replica SDs 0.05 to 0.08 K make the 0.3 to 0.4 K offset significant and physically small; cause not
    established). Temperature fluctuation is smaller on OpenMM: SD 1.23 vs 1.39 K (VAL-002, p 0.007) and 1.33 vs 1.72 K (VAL-004, p < 0.0001); the larger OpenMM system explains
    part of it (N-scaling alone predicts ratios of about 0.96 and 0.87, observed 0.88 and 0.78), so the thermostats' coupling differs too. DSSP most-common-code agreement within and
    across engines is the same (0.98; p 0.59 and 0.76).
  - **System size differs, by design.** OpenMM boxes are 8.3 percent (VAL-002) and 32.8 percent (VAL-004) larger by volume at the same nominal `box.distance_nm` (cubic
    edges 8.43 vs 8.21 and 8.00 vs 7.28 nm; 51,025 atoms for OpenMM VAL-004). That is what DD-267 decision N1 produces: `padding = 2 x distance`, a width of `max(2R+p, 2p)` against
    `editconf`'s diameter + 2d, so the OpenMM box is never smaller, and the gap depends on the solute's shape. Nothing reopens N1; the consequences are cost, and that a cross-engine
    comparison is not at the same system size. Density differences (0.9994 vs 1.0009, 1.0031 vs 1.0098 g/mL) are confounded by this and are not read as a barostat effect.
  - **VAL-006**, one replica each: RMSF profile r 0.69, persistent-contact Jaccard 0.667, DSSP agreement 0.955. The one persistent-contact
    difference worth naming is an Asp30 hydrogen bond present only in GROMACS; EV-BENCH-232 already records Asp29 and Asp30 as sensitive to the
    Open Babel build, so one replica each cannot attribute it to the engine.
  - **Throughput**, L4: VAL-004 ligand parameterization 119 s and preparation 101 s once, then 422 s (equilibration plus 1 ns) and 78 s
    analysis per replica; the 10 ns run's MD stage 3528 s (about 345 s per ns of production). Not comparable with the CPU GROMACS runs.
  - **Power.** The roughly one-SD offsets (VAL-002 RMSD, VAL-004 Rg) need about 15 to 17 replicas per arm for 80 percent power; the smaller ligand
    offsets (d about 0.4) need about 95 to 100. Replication will not resolve them; an equivalence test with a margin fixed beforehand would.
  - **Provenance.** A replica's `md.ledger.run_provenance.json` records the declared seed (OpenMM 42 for all five; GROMACS 20260807 for all three of VAL-002's
    `run_output_v1_replicas`) while the per-replica seeds are in `run_manifest.json` or the `.mdp`; the replicas were independently seeded (42 to 46).
- **Interpretation (2026-10-03, no new runs).**
  - **What equivalence is supported.** The 90 percent confidence interval of the OpenMM minus GROMACS difference, as a share of the GROMACS mean: Rg within 2.7 percent
    (VAL-002) and 7.5 percent (VAL-004), mean RMSF within 7.2 and 7.5 percent, backbone RMSD only within 22.6 and 21.7 percent, ligand COM displacement only within 28.5 and 98.3
    percent. "Indistinguishable" holds throughout; equivalence is supported only for Rg and RMSF, at margins of about 3 to 8 percent. The margins are read from the data after the fact and
    are exploratory, not pre-specified.
  - **No engine bias was detected.** Across nine systems (two replicated, seven single-run) the mean relative OpenMM difference is +1.2 percent for RMSD (median -2.5, Wilcoxon p
    0.57), +0.1 percent for Rg (p 0.91) and -1.8 percent for mean RMSF (p 0.65). With n = 9 and per-system noise of this size that is absence of evidence for a bias, not evidence of
    none, and it does not cover temperature: OpenMM runs 0.3 to 0.4 K warm on both replicated systems and its temperature fluctuation is smaller (see Ensemble parity above).
  - **1 ns is not the long-run picture.** Against the 95 percent prediction interval of the five 1 ns replicas (|z| > 3.04), the VAL-004 10 ns run has six of ten 0.5 ns windows
    outside it for RMSD, five of ten for ligand pose RMSD (z up to +4.5, from about 2 ns on) and one of ten for ligand COM displacement (z +3.2; the next largest, +3.0, is inside); Rg
    is inside in all ten. The 10 ns run is one realization (own preparation) whose first window is already z +3.2, so it may be a high sample. Every 1 ns comparison, GROMACS
    references included, therefore samples the pre-drift window only and cannot speak to later ligand-pose behaviour.
  - **No per-residue or per-contact difference survives multiple-testing correction** (BH-FDR; RMSF 163 and 159 residues, contacts 13 and 14). PCA variance in PC1
    to PC3 is the same (0.389 vs 0.386, 0.418 vs 0.407). The one raw outlier is the VAL-004 THR113 hydrogen bond (OpenMM 0.18 vs GROMACS 0.55, raw p 0.008, about
    q 0.11): a candidate, not a finding.
  - **Single-run systems.** Each single-pair difference is divided by sqrt(2) times the within-engine replica coefficient of variation (RMSD 13.3, Rg 2.8, RMSF 4.5 percent,
    pooled over VAL-002 and VAL-004 in both engines), the spread expected of a difference between two single runs; with the plain CV the VAL-006 RMSF difference would read z -3.4. Only
    that difference (-15.4 percent, z -2.4) exceeds two noise units; VAL-012 RMSD (+32.3 percent, z +1.7) does not. Both are candidates for replication.
- **Related:** DD-306, DD-308, DD-315, DD-316, DD-318, DD-319, DD-267, `EV-MD-*`, `EV-BENCH-232`.

- **Addendum (2026-10-06, DD-330).** The OpenMM runs of this entry were built at a 1.0 nm non-bonded cutoff whatever the force field; since DD-330 an OpenMM run uses the force field's own (GAFF2, CGenFF, CHARMM 1.2 nm, OpenFF 0.9 nm). Its results are therefore of a different protocol from a later OpenMM run and are not comparable with one. The values above are unchanged.

## EV-BENCH-234: Local CPU parity probes, OpenMM against GROMACS: five new findings (DD-321 to DD-324 and a message gap), and what already-existing runs show is at parity

- **Date:** 2026-10-03. **Source tree:** `origin/main` 6a63970. **Hardware:** this workstation, at most 6 threads, no GPU. OpenMM 8.5.2 (CPU platform), GROMACS 2026.3.
  Probe system: FKBP12 apo, chain A of the VAL-012 input (107 residues, 26,918 atoms in the 0.9 nm box, net charge +1 e). Everything went through the package (`md prepare`,
  `md run`, `validate-config`, `ExecutionPolicy.build_plan`); runs were 14 to 34 ps and are probes, not benchmarks.
- **Result.**
  - **OpenMM runs are labelled GROMACS in the generated provenance** (DD-321). `PROVENANCE.md`, the methods paragraph and `CITATION.txt` of an OpenMM run say GROMACS and cite
    gromacs.org, because the engine is inferred from `gromacs_version`, which the orchestrator fills with the OpenMM version string. The manifest's `md_stage.execution.engine` (DD-261) already
    distinguishes the engines and is not used. Seen in every batch-2 run.
  - **OpenMM ignores eight GROMACS-vocabulary protocol keys** (DD-322): `tcoupl`, `pcoupl`, `pcoupltype`, `tau_t_ps`, `tau_p_ps`, `compressibility_bar`, `emtol_kj_mol_nm`, `energy_output_interval_ps`.
    `validate-config` is OK and the plan carries tau_t, tau_p, compressibility, emtol and the energy interval; its validation outcomes name only `tcoupl` and `pcoupl` ("preserved as declared") and `pcoupltype`
    ("within declared scope"), and none of the eight reaches OpenMM. OpenMM's own `openmm.friction_per_ps` and `openmm.state_report_interval_steps` exist and are not mapped. The OpenMM probe used
    tau_t 5.0, tau_p 20.0, compressibility 1e-6, emtol 10 at 4 fs; a separate GROMACS run used different non-default values of the same keys (tau_t 1.0, tau_p 5.0, compressibility 1e-5, emtol 500,
    cutoff 1.0 nm, energy interval 0.5 ps) and wrote them into its `.mdp` files (`tau-t = 1.0`, `tau-p = 5.0`, `compressibility = 1e-5`, `emtol = 500.0`, `nstenergy = 250`, `rvdw = rcoulomb = 1.0`). Only the cutoff
    is also honoured by OpenMM (DD-301).
  - **A 4 fs run with all-bonds and no HMR is accepted by both engines and records no caveat** (DD-323), although protocol identity already keeps it out of v1 evidence (DD-153). OpenMM integrates at 4 fs
    (state rows 2.00 ps apart for a 500-step reporter). Both complete; 10 ps (OpenMM) and 20 ps (GROMACS) show no detectable effect: temperature 301.3 against 299.1 K (OpenMM), 300.37 against 299.76 K
    (GROMACS), GROMACS potential energy differing by about 1.3 SD and conserved-energy drift of opposite signs. The probe cannot confirm or refute the HMR requirement.
  - **GROMACS preparation is not repeatable and resume re-runs it** (DD-324). `genion` places the ion randomly: three identical preparations gave three different `system_ions.gro`
    bodies; `md run --resume` of a finished run replaced `prep/system_ions.gro` while `production.xtc` and `production.tpr` were byte-identical.
  - **Missing-atom receptors on GROMACS are refused cleanly but less informatively than on OpenMM.** Exit 1, no traceback, an 82-line raw `pdb2gmx` dump. A missing side-chain
    atom names residue 50 LEU and atom CG; a missing backbone atom says "1 missing atoms in molecule Protein_chain_A" with no residue or atom, where DD-302 names both for OpenMM.
    A message gap, not a wrong-result defect; no DD filed.
- **Already at parity, from existing runs (no new probe).**
  - Multi-chain imaging: VAL-006 GROMACS backbone RMSD 0.103 nm, RMSF profile sane.
  - Single-chain ligand imaging: the maximum GROMACS ligand COM displacement over 26 v1 runs is 0.56 nm, with no box-sized jump (compare OpenMM before DD-315, 8.4 nm).
  - Cutoff: honoured; `VAL-006_1HXW/run_output_cutoff10` and `run_output_cutoff12` have `rvdw = rcoulomb = 1.0` and `1.2`.
  - Missing terminal oxygen: handled on GROMACS (3HTB, 1IEP and 4EY7 all ran).
- **Limitations.**
  - One small protein, no ligand; the ligand-parameterisation and complex paths were not probed.
  - 14 to 34 ps, so physical effects of 4 fs or of the ignored keys cannot be seen; the probes establish what the package accepts and records, not what the dynamics do.
  - The resume probe used a finished run; a part-way resume was not tried.
  - CPU load from another process (about 7 cores) slowed the OpenMM runs; wall times are not reported as performance.
  - Thread cap 6 (workstation constraint for this session), not the 8 of the project's usual convention.
- **Evidence.** `experiments/OPENMM_CAMPAIGN_2026-10/parity_probes/` on D: (configs in `inputs/`, logs in `logs/`, generated `.mdp` files, manifests and state CSVs in `summaries/`, `cmp_dt.py`)
  and `FINDINGS.md` F-15 to F-19. Single-copy outside version control. The pre-change md5s 56f16969 (first preparation) and d7b33746 (before the resume) were printed to the console and the workspace was then overwritten by the action under test; they are recorded in `summaries/CONSOLE_RECORDED_VALUES.txt` and are not archived. `seed_probe.py` (DD-319) and its output, the b05 DCD check (DD-318) and the GROMACS ligand-COM maximum are in `logs/`.
- **Related:** DD-321, DD-322, DD-323, DD-324, DD-267, DD-302, DD-306, DD-315, DD-153, DD-138, `EV-BENCH-233`.

- **Addendum (2026-10-06, DD-330).** The OpenMM runs of this entry were built at a 1.0 nm non-bonded cutoff whatever the force field; since DD-330 an OpenMM run uses the force field's own (GAFF2, CGenFF, CHARMM 1.2 nm, OpenFF 0.9 nm). Its results are therefore of a different protocol from a later OpenMM run and are not comparable with one. The values above are unchanged.

## EV-BENCH-235: Resume probes: the resume fingerprint omits engine, box and ions and a refused resume still rewrites `prep/` (DD-325); part-way GROMACS interruptions resume cleanly (DD-324 addendum); a replica workspace records the declared seed (DD-326); resume rebuilds the manifest and `PROVENANCE.md` from the re-run stages only (DD-327)

- **Date:** 2026-10-03. **Source tree:** `origin/main` `fe99715` (run with `PYTHONPATH=<worktree>/src`, `dock2md.__file__` checked). **Hardware:** this workstation, at most 6 threads (`--threads 6`, `OPENMM_CPU_THREADS=6`), no GPU. GROMACS 2026.3, OpenMM 8.5.2 (CPU platform).
  Probe system: FKBP12 apo as in EV-BENCH-234 (26,918 atoms, 8,418 waters, 0.9 nm box, net charge +1 e, so one chloride). Stages: 2 ps NVT, 2 ps NPT and 10 ps production for the resume-gate probes, 40 ps production for the interruption probes. These are probes of what the package accepts, records and rewrites, not benchmarks. Everything went through `dock2md md run`; each probe was run in place from a fresh run, except that the refused-resume probe (p4) reused the workspace of the box-margin probe after its resume.
- **Result.**
  - **The resume gate does not see the engine, the box, the ions or `openmm.*`** (DD-325). `snapshot_gate.py` loads seven configurations through the package's loader and checks each with `MDRunProvenance.check_compatible` against a record captured from the base OpenMM configuration. The unchanged configuration passes and `temperature_k` 300 to 310 is refused (the two controls). Passing the gate: `--engine gromacs`, box margin 0.9 to 1.5 nm, box type cubic to dodecahedron, ion concentration 0 to 0.15 M, `openmm.friction_per_ps` unset to 5.0. The snapshot's keys are `docked_complex_path`, `force_field_family`, `identifier`, `mode`, `protocol`, `receptor_path` and `reference_ligand_path`.
  - **A changed box margin on a finished GROMACS run exits 0, leaves the run alone and rewrites its description** (DD-325). Resuming the 0.9 nm run with 1.5 nm: `prep/` box 6.5124 to 7.7124 nm; `production.xtc`, `.tpr`, `.gro` and `.cpt` byte-identical (the trajectory still has 11 frames of 26,918 atoms); `run_manifest.json` `solvation.box_distance_nm` 0.9 to 1.5 and `system_composition` 26,918 atoms, 8,418 waters, 276.2 nm³ to 45,761 atoms, 14,699 waters, 458.7 nm³; the methods paragraph in `PROVENANCE.md` changes with it ("... 1.5 nm solute-to-edge margin, containing 14699 TIP3P water molecules ... 45761 atoms in a 458.7 nm³ box").
  - **An engine switch on resume fails, exit 1, after writing into the workspace** (DD-325). OpenMM workspace with `--engine gromacs`: GROMACS preparation files appear in `prep/` beside `system.pdb` and `system.xml`, the stages are skipped as complete, and analysis fails with "No production trajectory found at .../production.xtc ... its ExecutionPlan settings must include 'trajectory_interval...'", a message about the plan that never names the engine. GROMACS workspace with `--engine openmm`: `prepared.json`, `system.pdb` and `system.xml` appear in `prep/`, and the MD stage fails with an uncaught `ValueError: Invalid input string` and a traceback (`openmm_backend.run_all_stages` reads the GROMACS coordinate file recorded in the ledger as OpenMM XML). In both the original trajectory and checkpoint were checksum-identical afterwards and the manifest still named the original engine.
  - **A refused resume still rewrites `prep/`** (DD-325). `temperature_k` 310 against a 300 K record: "System preparation ... done (0.4s)", then the refusal, exit 1; the three `prep/*.gro` files all have new checksums.
  - **Interruption part-way through a GROMACS stage resumes to a valid trajectory** (DD-324 addendum). A 40 ps production stage was interrupted after about 1 MB of trajectory. SIGKILL: ledger left at `production,running`, no `production.cpt`, `--resume` exit 0 ("attempting checkpoint continuation of interrupted stage 'production'"), the stage re-ran from step 0 (no "Reading checkpoint" in `production.log`; its only checkpoint is the one written at step 20000, the end), 41 frames from 0.0 to 40.0 ps, strictly increasing, no duplicate times, 26,918 atoms. SIGINT to the process group: `mdrun` printed "Received the INT signal, stopping within 80 steps" and wrote `production.cpt`; the ledger records `production,failed`, exit code 1, 66.2 s; `--resume` exit 0 with no continuation attempt, production re-ran from step 0 (252.6 s) and the checkpoint written at the interrupt was not used; same 41-frame result. `prep/system_ions.gro` was replaced in both (DD-324). That a `failed` stage is re-run from the start, and not continued from the checkpoint a signal leaves, is DD-158's observation (stage-granular resume throws away a usable checkpoint, framed there as a provenance question first); it is not filed again.
  - **A resumed GROMACS run's manifest and `PROVENANCE.md` cover only the stages it re-ran** (DD-327). Fresh 2+2+10 ps run, then `md run --resume` with nothing changed: `PROVENANCE.md` 20 headings to 17 ("Effective simulation parameters", "Equilibration evidence" and "Commands executed" gone), `effective_mdp` and `equilibration_evidence` absent from the manifest, `commands_executed` empty, `derived_parameters` and `system_composition` kept, the "Stage status" wall times gone, and the methods paragraph reduced to its LINCS and thermostat clauses (PME, cutoff, dispersion correction and the LINCS order and iterations are lost); `analysis/rmsd.csv` checksum 24abd020 in the fresh run, the unchanged resume and the 1.5 nm box resume, so the analysis is unaffected. After the SIGKILL and SIGINT resumes all 20 headings remain but the parameter table, the commands table and the equilibration evidence hold the `production` stage only. The 1.5 nm resume also printed MDAnalysis's "Reload offsets from trajectory" warning; so did the unchanged resume, and the fresh run did not, so it belongs to re-analysis and not to the box change.
  - **A replica workspace records the declared seed** (DD-326). In `b03_VAL-004_x5`, `run_manifest.json` and the `PROVENANCE.md` replica table list seeds 42 to 46, while every one of the five replicas holds `md.ledger.run_provenance.json` with `effective_config.protocol.seed = 42`, the only seed anywhere in the replica workspace.
- **Limitations.**
  - One small protein, no ligand; the complex paths were not probed.
  - The consequence of a changed `openmm.friction_per_ps` on a part-way OpenMM resume is read from source (`openmm_backend.py` builds the integrator from the current configuration, then `loadCheckpoint`), not run. A part-way GROMACS resume with a changed box was not run. OpenMM interruption was not probed locally (the one kill point is in EV-BENCH-233 and DD-318). Neutral systems, where `genion` adds nothing, were not probed.
  - A first attempt that resumed a copy of a workspace failed with a message naming the original workspace, because the ledger stores absolute artifact paths. Whether a moved or copied workspace is safe to resume was not investigated; every reported probe was run in place from a fresh run.
  - This closes the limitation "a part-way resume was not tried" in EV-BENCH-234 for GROMACS, for the no-checkpoint and SIGINT cases only.
  - Thread cap 6 (workstation constraint for this session), not the 8 of the project's usual convention. The CPU runs were not timed as performance.
- **Evidence.** `experiments/OPENMM_CAMPAIGN_2026-10/parity_probes/resume_probes/` (absolute path in `EV-BENCH-236`, "Where the evidence is") on D:: `inputs/` (configs, `receptor.pdb`), `scripts/` (`snapshot_gate.py`, `snap.sh`, `snap_omm.sh`, `interrupt_probe.sh`, `xtc_times.py`, `env.sh`), `snapshot_gate.out`, `p1_box_margin/` (before and after manifests, `PROVENANCE.md`, checksum snapshots, run and resume logs), `p2_engine_switch/`, `p3_interrupt/` (summaries, ledgers, logs; `recheck/` holds the 41-frame check of both resumed trajectories, the `production.log` of both, and their `PROVENANCE.md`), `p4_refused_resume/`, `p5_resume_provenance_sections/` (fresh, unchanged-resume and box-resume `PROVENANCE.md`, manifests and `rmsd.csv`), and a `README.txt`; and `FINDINGS.md` F-20 to F-22. Single copy on D:, not on Drive (no `rclone` in the session), outside version control. The batch-2 outputs for DD-326 are in `results_batch2/b03_VAL-004_x5/`, archived with the batch-2 results.
- **Related:** DD-325, DD-326, DD-327, DD-324, DD-318, DD-306, DD-319, DD-158, DD-137, DD-076, `EV-BENCH-233`, `EV-BENCH-234`.

## EV-BENCH-236: The DD-325, DD-326 and DD-327 changes do not disturb existing runs or validations, and do what they were written to do, checked through the package

- **Date:** 2026-10-04. **Source tree:** `origin/main` `18f201f` plus the commits of branch `fix/resume-gate-order-fingerprint-provenance` (`md_resume.py`, `md_run_orchestrator.py`, `run_manifest.py`, `publication_provenance.py`; 4 files, 318 insertions, 25 deletions in `src/`), run with `PYTHONPATH=<worktree>/src` and `dock2md.__file__` checked. **Hardware:** this workstation, at most 6 threads, no GPU; GROMACS 2026.3, OpenMM 8.5.2 (CPU). Probe system: FKBP12 apo as in `EV-BENCH-234` and `EV-BENCH-235` (26,918 atoms, 0.9 nm box); runs of 2 + 2 + 10 ps, and 40 ps production for the interruption.
  The change edits infrastructure (the resume gate and the order of steps in the orchestrator), which `CLAUDE.md` section 5 freezes, on the owner's conditional go-ahead: proceed if it improves the package without invalidating existing validations. This entry is the evidence for the second half of that condition.
- **What was not touched.** `git diff --name-only origin/main..HEAD` contains none of `mdp_generator.py`, `*.mdp.j2`, `protocol_identity*.py`, `simulation_engine.py`, `execution_policy.py`, topology or restraint generation. No stage is run differently: the changes are the order of one check, what the resume fingerprint holds, and two additive fields in the records and documents. No corpus run needs to be repeated.
- **Result.**
  - **Existing records are unaffected** (DD-325). `old_records_vs_new_gate.py` takes every real `md.ledger.run_provenance.json` it can find, 86 files: 74 corpus records written by dock2md 0.1.0 (11) and 0.2.0 (63), and 12 batch-2 replica records written by 0.3.0rc2, all with the seven original keys. With the version check isolated, the new gate accepts all 86 unchanged, refuses all 86 when the protocol is changed by one key, and accepts all 86 whatever value the three new keys take (an absent key means "not recorded"). This is a back-compatibility check: run on `origin/main` it gives the same counts, so it shows that the new gate does not break old records, not that the two sources differ. As found, the 74 corpus records are already refused by the existing `dock2md_version` check, so none of them was resumable before this change either.
  - **The box-margin resume is refused before anything is prepared** (DD-325). The fresh GROMACS run resumed with `solvation.box.distance_nm` 0.9 to 1.5: exit 1, zero "System preparation" lines, and the message lists "solvation.box.distance_nm = 0.9" against "= 1.5"; the checksums of `prep/*.gro` and of `sim/production.xtc`, `.tpr`, `.gro` and `.cpt` are identical before and after. Before the change this exited 0, rewrote `prep/` and regenerated the manifest and methods paragraph for a 45,761-atom system (`EV-BENCH-235`).
  - **A refused protocol change no longer rewrites `prep/`** (DD-325). `temperature_k` 310 against 300, nothing else changed (`e1/b2_T310only.*`): exit 1, zero preparation lines, the three `prep/*.gro` and the four `sim/` files identical afterwards (before, all three `prep/*.gro` had new checksums). The first run of this check (`e1/b_T310.*`) used a configuration that changed the temperature and the box margin together; it gave the same result, but it was described as a temperature change, which it was not, and a reviewer caught that.
  - **An engine switch is refused by name** (DD-325). A finished OpenMM run whose record was written by the new code (it holds `engine = 'openmm'` and the solvation mapping), resumed with `--engine gromacs`: exit 1, zero preparation lines, "engine = 'openmm'" against "engine = 'gromacs'" and "use a new workspace to run with another engine"; the file list of `prep/` and the checksums of `system.pdb`, `system.xml`, `production.dcd` and `production.chk` are unchanged and no GROMACS file was written. Before the change this wrote GROMACS preparation into the OpenMM `prep/` and failed in analysis with a message about the plan.
  - **A run that is not resumed is unchanged** (DD-327, DD-326). A fresh GROMACS run of the new code has the same 20 `PROVENANCE.md` headings and the same 18 `md_stage` keys and top-level manifest keys as a fresh run of the previous code, no `resume` key and no mention of resuming. Its `run_provenance.json` holds `engine`, `openmm` and `solvation` besides the original seven keys, and no `replica` object (one replica). For a multi-replica run that was not resumed (fake engines), the entries of `md_stage.replicas` hold exactly index, label, seed, stage status and workspace: a review found the first version wrote `"resume": null` into each of them, because `_drop_none` does not recurse into lists; fixed and tested.
  - **A resumed run says so, replica by replica** (DD-327 b). Resuming the finished run: accepted, exit 0, `resume` = stages reused em, nvt, npt, production, none executed, and a "Resumed run" section and a methods sentence in `PROVENANCE.md`. A SIGKILL inside production, then `--resume`: exit 0 and a valid trajectory (41 frames from 0.0 to 40.0 ps, strictly increasing, no duplicate times, 26,918 atoms); `resume` = reused em, nvt, npt, executed production, interrupted production; 21 headings (20 plus the new section). The saved document of that run said "continuing the interrupted stage", which was wrong because no checkpoint existed and the stage restarted from step 0; the wording now follows `continued_stages` ("was run again from its start"), re-rendered from the same manifest in `e2_interrupt/rerender_with_final_code.txt`. In a multi-replica run each replica's entry in `md_stage.replicas` carries its own record and the section lists every replica; the first version described replica 1 only, so with replica 1 finished and replica 2 interrupted it said "this invocation executed: none" while replica 2 ran production (review finding, fixed, tested with fake engines).
  - **Two defects were found by running the real pipeline and fixed** (and three more by the reviews of #345, above: the null keys, the replica-1-only section, and v2 stage ordering): the stage order of the `resume` record (the first resume of a finished run gave `nvt, em, production, npt` because skipped stages reach `stage_status` in set-iteration order), and the "continuing" wording above. The unit tests had missed both because their fake `stage_status` was already in order and had no interrupted case.
  - **Unit tests.** 52 new tests in four files. Against the previous source 38 fail (the new behaviour) and 14 pass (controls: a resume with no record, an accepted resume still preparing, a record without the new keys, a run that was not resumed, a single replica). The full `pytest -m "not slow" tests` on the branch, with the worktree source: 5668 passed, 28 skipped, 110 deselected, exit 0; the same command on `main` gave 5616 passed with the same skipped and deselected counts.
- **Limitations.**
  - The slow tier (real GROMACS and ACPYPE integration tests) was not run, nor was any corpus run repeated; the evidence is the targeted runs above and the unit suite. That no corpus run is affected rests on the diff touching no stage-execution or protocol file and on the 86 real records.
  - One small protein with no ligand; the complex paths were not run. A multi-replica run, resumed or not, was exercised only with fake engines.
  - A record written before this change cannot show an engine, box or ion change. The scientific configuration still outside the fingerprint (`openff_offxml`, `cgenff_*`, `metal_site_policy`, `ligand_resname_override`, `charmm_gui_*`, `replicas`) was not probed.
  - DD-327 (a), restoring the content of a resumed run's tables, is not done, so a resumed run's document is still partial; it now says so. For a protocol-v2 run only the manifest record exists: `PROVENANCE.md` cannot be written for a v2 manifest at all, which the review found and which predates this change (DD-328).
  - The OpenMM record check used a run that had finished, not one interrupted part-way (a first attempt to interrupt it did not kill it). Thread cap 6, not the 8 of the project convention.
- **Where the evidence is.** Every relative path cited by `EV-BENCH-233` to `EV-BENCH-236` and by DD-318 to DD-327 (`experiments/OPENMM_CAMPAIGN_2026-10/...`, `parity_probes/...`, `results_batch2/...`) is relative to the campaign directory `/mnt/d/Research_works/Dock2MD/Claude/experiments/OPENMM_CAMPAIGN_2026-10/` (Windows: `D:\Research_works\Dock2MD\Claude\experiments\OPENMM_CAMPAIGN_2026-10\`). That directory is not in git and is not under the canonical checkout's `experiments/`. It also is not the same tree as `/home/mushakibbb/Gromacs/claude`, although `CLAUDE.md` section 1 describes that checkout as a bind mount of `D:/Research_works/Dock2MD/Claude`. A copy of its files under 20 MB (excluding `*.tgz`, `traj/` and `full/`) was refreshed on 2026-10-04 at `/home/mushakibbb/Gromacs/wt-openmm-campaign/experiments/OPENMM_CAMPAIGN_2026-10/`; the 2.4 GB `results_batch2/out2.tgz` (md5 a615943cc438d6eb3562dcdf2e751657) exists on D: and, with the batch-2 results, on the secondary Drive archive. The evidence of this entry is in `parity_probes/resume_probes/fix_validation/`: `old_records_vs_new_gate.py` and its output, `e1/` (the GROMACS runs: fresh, refused, unchanged resume, before and after manifests and documents), `e2_interrupt/`, `e3_engine_switch/`. `FINDINGS.md` F-23 is the campaign note.
- **Related:** DD-325, DD-326, DD-327, DD-328, DD-324, DD-321, DD-133, DD-137, `EV-BENCH-235`, `EV-BENCH-234`, `EV-BENCH-233`.


## EV-BENCH-237: The DD-329 fingerprint and layout checks do not disturb existing records, and refuse what they were written to refuse, checked through the package

- **Date:** 2026-10-05. **Source tree:** `origin/main` `fe7176b` plus branch `fix/dd329-resume-fingerprint-chemistry` (`md_resume.py` and `md_run_orchestrator.py`; two files in `src/`), run with `PYTHONPATH=<worktree>/src` and `dock2md.__file__` checked. **Hardware:** this workstation, at most 6 threads, no GPU; GROMACS 2026.3. Probe system: FKBP12 apo with GAFF2, 2 ps nvt, 2 ps npt, 10 ps production, seed 7 (`run_tiny.yaml`, the input of `EV-BENCH-235` and `EV-BENCH-236`). The real runs below used the first version of the branch; the two later fixes touch the CHARMM-GUI entry (absent in an apo run) and the both-layouts case (not present in the probe workspace), so the real runs apply unchanged to the final head, which the unit tests cover.
  The change edits the resume gate, which `CLAUDE.md` section 5 freezes, under the owner's exception for the resume work. No stage is run differently. No file of the protocol-v1 freeze was touched: `mdp_generator.py`, `*.mdp.j2`, `protocol_identity*.py`, `preparation_engine.py`, `solvation.py`, `simulation_engine.py`, `execution_policy.py` and topology and restraint generation are all absent from the diff.
- **Result.**
  - **Existing records are unaffected.** The check of `EV-BENCH-236` (`old_records_vs_new_gate.py`, extended to set the five new keys to arbitrary values) was run on the same 86 real `md.ledger.run_provenance.json` files: 11 from dock2md 0.1.0, 63 from 0.2.0, 12 from 0.3.0rc2. With the version check isolated, all 86 are accepted unchanged, all 86 are refused when the protocol changes by one key, and all 86 are accepted whatever value the new keys take. As in `EV-BENCH-236`, this shows that the gate does not break old records and not that two sources differ; the 74 records of 0.1.0 and 0.2.0 are refused by the version check as found.
  - **A changed `metal_site.policy` is refused before anything is touched.** A fresh run of the probe system exited 0. The same workspace resumed with `metal_site.policy: acknowledge` exited 1 with "metal_site_policy = 'refuse'" recorded against "metal_site_policy = 'acknowledge'" this invocation, and the md5 of every file under `prep/` and `sim/` was identical before and after.
  - **A layout switch is refused.** The same single-replica workspace resumed with `replicas: 3` exited 1 ("this workspace holds a single-replica run, and this invocation declares 3 replicas"), with `prep/` and `sim/` identical and no `replica_*` directory created.
  - **An unchanged resume still works.** It exited 0 and reported "resuming after 4 completed stage(s)". The record the fresh run wrote holds the five new keys (`metal_site_policy: refuse`, the others null).
  - **Unit tests:** 27 new. Against the unfixed source the file does not collect (the layout function does not exist); with that one function stubbed to a no-op on an extract of `fe7176b`, 20 fail and 7 pass, the 7 being controls against over-refusal. The fast suite on the final head: 5695 passed, 28 skipped, 110 deselected, exit 0, against 5668 passed on `fe7176b` (the first version of the branch, with 22 tests, gave 5690).
  - **Review.** An independent review of the first version found two defects, both fixed before merge and now pinned by tests: a workspace holding records of both layouts was refused under every replica count, and the CHARMM-GUI entry held only the project directory, so on the OpenMM route a changed ligand directory or pose was accepted.
- **Not shown.** A real CHARMM-GUI, CGenFF or OpenFF resume; a resume across a 3 to 5 replica change on a real run (covered by unit tests only); OpenMM.
- **Where the evidence is.** `experiments/OPENMM_CAMPAIGN_2026-10/parity_probes/resume_probes/dd329_validation/` under the campaign directory named in `EV-BENCH-236`: the extended check and its output, the three configurations, the md5 lists before and after, the error text of each refusal, the record the fresh run wrote and the fast-suite output. Single copy on D:, outside version control.
- **Related:** DD-329, DD-325, DD-326, DD-327, `EV-BENCH-236`.


## EV-BENCH-238: The DD-324 prepared-system reuse keeps a resumed GROMACS run's `prep/` byte-identical, and a fresh run is unchanged, checked through the package

- **Date:** 2026-10-05. **Source tree:** `origin/main` `28b204f` plus branch `fix/dd324-gromacs-prep-reuse` (`gromacs_backend.py`, plus one comment in `md_run_orchestrator.py`), run with `PYTHONPATH=<worktree>/src` and `dock2md.__file__` checked; the baseline is a worktree of `28b204f`. **Hardware:** this workstation, at most 6 threads (`taskset -c 0-5`, `--threads 6`), no GPU; GROMACS 2026.3. The real runs below were repeated on the final source after the review added dock2md's version, the preparation-source digest and the ligand paths to the fingerprint. Systems: FKBP12 apo with GAFF2 (the input of `EV-BENCH-234` to `EV-BENCH-237`; 2 ps nvt, 2 ps npt, 10 ps production, seed 7) and VAL-004 (1RA2 with folic acid, GAFF2 and ACPYPE; 2 + 2 + 10 ps, `em_nsteps: 5000`).
  The change edits the preparation backend, which `CLAUDE.md` section 5 freezes, on the owner's decision of 2026-10-05. `preparation_engine.py`, `solvation.py`, `mdp_generator.py`, `*.mdp.j2`, `protocol_identity*.py`, `simulation_engine.py` and `execution_policy.py` are untouched.
- **Result.**
  - **Apo, resume.** A fresh run exited 0. `md run --resume` exited 0 and logged "Reusing the prepared system", and the md5 of all 37 files under `prep/` and `sim/` was identical before and after, `system_ions.gro` included (81fd34f1 both times). On the baseline, the same sequence replaced `system_ions.gro` (4139076d to 2bbff266), `ions.tpr` and `mdout.mdp`, as DD-324 described.
  - **Complex, resume.** The first run of this probe did not reuse anything: the ligand `.itp` and coordinate file changed on every invocation, and the only difference was ACPYPE's creation line (a timestamp), which the fingerprint then included. After the fingerprint left that line out, a fresh VAL-004 run and two consecutive `--resume` runs all exited 0, both resumes logged the reuse, and the 41 files under `prep/` and `sim/` were identical across all three states.
  - **A fresh run is unchanged.** Against the baseline, a never-resumed fresh run has the same PROVENANCE headings (18 apo, 21 complex), the same manifest key set, and the same `effective_mdp` apart from `gen-seed`, which GROMACS draws at random when none is declared (the apo configuration declared one and is equal in full). The deterministic preparation files agree: `system_solv.gro` bodies, `posre.itp`, `prepare.mdp`, `receptor.top` and the complex `system.top` differ only in generated comment lines, `.gro` titles and the workspace name. The file list differs by one entry, `prep/prepared.json`.
  - **Unit tests:** 32 new. With the names the change adds given placeholders on a worktree of `28b204f`, 7 fail and 25 pass, the 25 being controls against over-reuse. Removing the ligand path, dock2md's version and the preparation-source digest from the fingerprint makes the three tests that pin them fail, and nothing else.
  - **Fast suite:** 5727 passed, 28 skipped, 110 deselected, exit 0, against 5695 passed on `28b204f` (the 32 new tests). The runs of the first version of the branch (23 tests) and of the revision before the review fixes gave 5718 and one half-edited-docs failure respectively, and are superseded.
- **Not shown.** CGenFF or CHARMM-GUI-through-GROMACS preparation (unit tests only); a resume interrupted part-way through a stage (this probe resumed finished runs, though the prepared system is reused the same way); neutral systems, where `genion` adds nothing.
- **Where the evidence is.** `experiments/OPENMM_CAMPAIGN_2026-10/parity_probes/resume_probes/dd324_validation/` under the campaign directory named in `EV-BENCH-236`: `apo/` (configuration, script, md5 lists before and after for the branch and the baseline, logs, the record) and `final_source/` (the repeat on the final source: script, md5 lists, logs) and `complex_val004/` (configuration, script, the three md5 lists, logs, the record, and the fingerprint inputs of the first attempt that exposed the timestamp). Single copy on D:, outside version control.
- **Related:** DD-324, DD-306, DD-325, DD-329, DD-311, `EV-BENCH-234`, `EV-BENCH-235`, `EV-BENCH-236`, `EV-BENCH-237`.


## EV-BENCH-239: A resumed GROMACS run restores the captured detail of the stages it skips, checked through the package

- **Date:** 2026-10-05. **Source tree:** `origin/main` `236b960` plus branch `fix/dd327a-resume-restores-stage-detail` (`simulation_engine.py`, `md_run_orchestrator.py`, `publication_provenance.py`; and `gromacs_backend.py` for the ion-order fix of DD-324's record), run with `PYTHONPATH=<worktree>/src` and `dock2md.__file__` checked. **Hardware:** this workstation, at most 6 threads (`taskset -c 0-5`, `--threads 6`), no GPU; GROMACS 2026.3. System: FKBP12 apo with GAFF2 (the input of `EV-BENCH-234` to `EV-BENCH-238`); a finished run of 2 ps nvt, 2 ps npt, 10 ps production, and a 40 ps production killed with SIGKILL after about 1 MB of trajectory (`interrupt_probe.sh`).
  The change edits the stage runner and the resume path, which `CLAUDE.md` section 5 freezes, on the owner's decision of 2026-10-05. `mdp_generator.py`, `*.mdp.j2`, `preparation_engine.py`, `solvation.py`, `protocol_identity*.py` and `execution_policy.py` are untouched.
- **Result.**
  - **A finished run, resumed.** A fresh run and an unchanged `md run --resume` both exited 0. The resumed `run_manifest.json` holds `effective_mdp` and `equilibration_evidence` for all four stages, 8 `commands_executed` and the four stage wall times, each equal to the fresh run's, with the same key order (before the change the resumed manifest had none of them, `stage_wall_seconds` was `{}` and the document lost three sections). The resumed `PROVENANCE.md` has the 20 headings of the fresh one plus `### Resumed run`, and differs from the fresh document in exactly three places: the recorded command line (`--resume`), the Resumed-run section, and one sentence in the methods summary. The resume record reads `stages_restored` em, nvt, npt, production, `stages_not_restored` empty, `stages_executed` empty.
  - **A killed production stage, resumed.** The SIGKILL left a ledger of 8 rows and no checkpoint; the resume exited 0 and the production trajectory has 41 frames, 0 to 40 ps, strictly increasing, no duplicate time, 26,918 atoms. The manifest holds all four stages in `effective_mdp` and `equilibration_evidence`, 8 `commands_executed`, and the parameter table has the four columns em, nvt, npt, production (before the change it had production only). The resume record: `stages_restored` em, nvt, npt, `stages_executed` production, `interrupted_stage` production, and the document says production "was run again from its start", the truth when no checkpoint exists.
  - **Two defects the first real run found**, both fixed and now pinned by tests: the records were written with sorted keys, which reordered the parameter-table rows of restored stages and, in the same way, made `prepared.json` of DD-324 list ions as "1 CL, 0 NA" after a reuse; and the "Stage status" list of a resumed document was `nvt, npt, em, production`, in the iteration order of a frozenset (checked on the unfixed source across `PYTHONHASHSEED` 0 to 3: four different orders, none the run's). An independent review then bound each record to its ledger row (a `completed_at` timestamp written into both) and stopped restoring a stage that has no effective `.mdp`; the real probes were re-run on that final source.
  - **Unit tests:** 43 new in `test_dd327a_stage_records.py` (on `236b960` with placeholders for the names the change adds: 41 fail, 2 pass), and one new in the DD-324 file (fails on `236b960`, the other 32 pass). Removing the ledger-timestamp check or the effective-`.mdp` rule fails exactly the tests that pin them. The existing DD-327 (b) and DD-098 tests pass unchanged.
  - **Fast suite:** 5771 passed, 28 skipped, 110 deselected, exit 0, against 5727 passed on `236b960` (the 44 new tests). The runs of earlier revisions of the branch gave 5761 and are superseded.
- **Not shown.** OpenMM (not changed); a protocol-v2 run (its `PROVENANCE.md` cannot be written at all, DD-328, so only the manifest could carry restored detail, and none was run); a multi-replica resume through a real run (unit tests only); a stage continued from a real checkpoint (a SIGINT, which leaves one, was not repeated here).
- **Where the evidence is.** `experiments/OPENMM_CAMPAIGN_2026-10/parity_probes/resume_probes/dd327a_validation/` under the campaign directory named in `EV-BENCH-236`: the fresh and resumed manifests and documents of the finished run (first version, with sorted keys, and final), the killed run's summary, ledgers and resumed document, the scripts and the fast-suite output. Single copy on D:, outside version control.
- **Related:** DD-327, DD-324, DD-137, DD-150, DD-133, DD-328, `EV-BENCH-235`, `EV-BENCH-236`, `EV-BENCH-238`.


## EV-BENCH-240: `engine: openmm` refuses the GROMACS-only protocol keys it never reads and records what it used, and `engine: gromacs` is unchanged, checked through the package

- **Date:** 2026-10-06. **Source tree:** `origin/main` `8162d2e` plus branch `fix/dd322-openmm-protocol-honesty` (`md_workflow_config.py`, `execution_policy.py`, `md_run_orchestrator.py`, `publication_provenance.py`), run with `PYTHONPATH=<worktree>/src` and `dock2md.__file__` checked; the baseline is a worktree of `8162d2e`. **Hardware:** this workstation, at most 6 threads (`taskset -c 0-5`, `OPENMM_CPU_THREADS=6`, `--threads 6`), no GPU; OpenMM 8.5.2 on the CPU platform, GROMACS 2026.3. System: FKBP12 apo with GAFF2 (the input of `EV-BENCH-234` to `EV-BENCH-239`; 2 ps nvt, 2 ps npt, 10 ps production, seed 7), declared with `tcoupl: v-rescale`, `pcoupl: c-rescale`, `pcoupltype: isotropic`, as the shipped templates declare them.
  The change edits `execution_policy.py` and `md_run_orchestrator.py`, which `CLAUDE.md` section 5 freezes, on the owner's decision of 2026-10-05. `mdp_generator.py`, `*.mdp.j2`, `preparation_engine.py`, `solvation.py`, `simulation_engine.py` and `protocol_identity*.py` are untouched; no GROMACS code path changes (the engine argument defaults to GROMACS).
- **Result.**
  - **Refusals.** The OpenMM configuration with `tcoupl: nose-hoover`, and with `protocol.advanced.tau_t_ps: 5.0`, each exited 1 with "engine: openmm does not read 'protocol.tcoupl'" and "...'protocol.advanced.tau_t_ps'", and no workspace directory was created: nothing was prepared.
  - **OpenMM run, branch against main.** Both ran to completion (exit 0). The manifest's `validation_history` has 20 outcomes on main and 13 on the branch: the seven coupling outcomes (`tcoupl` at nvt, npt and production; `pcoupl` and `pcoupltype` at npt and production) are gone and nothing was added. On main the `PROVENANCE.md` lists five "preserved as declared" lines for `tcoupl` and `pcoupl` and mentions `v-rescale` three times and `c-rescale` twice; on the branch it has none of those. The branch's manifest carries `execution.realization` = `LangevinMiddleIntegrator`, `friction_per_ps` 1.0, `MonteCarloBarostat (isotropic)`, `barostat_frequency_steps` 25, `OpenMM LocalEnergyMinimizer, default tolerance` (main has no such entry), and its `PROVENANCE.md` has the line "Coupling (OpenMM): LangevinMiddleIntegrator, friction 1.0 /ps; MonteCarloBarostat (isotropic), a move every 25 steps; energy minimisation with OpenMM LocalEnergyMinimizer, default tolerance. The GROMACS coupling keys of the protocol ... are not used by this engine."
  - **GROMACS run, branch against main.** Both exited 0. The `validation_history` is identical (20 outcomes, equal), `execution` is `None` on both, the `PROVENANCE.md` headings are equal, and the OpenMM coupling line is absent.
  - **Unit tests:** 35 new. With placeholders for the names the change adds, on a worktree of `8162d2e`, 18 fail and 17 pass; removing the engine skip and the refusal fails 12. The 236 existing tests of the execution policy, the config loader, the orchestrator dispatch, DD-321 and DD-167 pass unchanged. The real probes above ran on the first version of the branch; the later fixes (a default in another case, `null`, the membrane refusal at plan time) do not touch the probed paths, and are covered by the unit tests.
  - **Fast suite:** 5806 passed, 28 skipped, 110 deselected, exit 0, against 5771 passed on `8162d2e` (the 35 new tests). The refusals were re-run on the final source: both exit 1 with no workspace created, and `tcoupl: V-Rescale` loads.
- **Not shown.** A non-default `openmm.friction_per_ps` through a real run (a unit test reads it from the backend object); the CHARMM-through-OpenMM route and a multi-replica OpenMM run; a GPU platform.
- **Where the evidence is.** `experiments/OPENMM_CAMPAIGN_2026-10/parity_probes/resume_probes/dd322_validation/` under the campaign directory named in `EV-BENCH-236`: the configurations, the script, the refusal messages, the OpenMM and GROMACS manifests and `PROVENANCE.md` of both trees, and the fast-suite output. Single copy on D:, outside version control.
- **Related:** DD-322, DD-321, DD-301, DD-261, DD-136, DD-063C, `EV-BENCH-234`, `EV-BENCH-233`.


## EV-BENCH-241: An OpenMM run builds its system at the force field's own non-bonded cutoff and records it, checked through the package

- **Date:** 2026-10-06. **Source tree:** `origin/main` `318ccc8` plus branch `fix/openmm-ff-policy-cutoff` (`md_workflow_config.py`, `md_run_orchestrator.py`, `md_resume.py`, `publication_provenance.py`, a comment in `openmm_backend.py`), run with `PYTHONPATH=<worktree>/src` and `dock2md.__file__` checked. **Hardware:** this workstation, at most 6 threads (`taskset -c 0-5`, `OPENMM_CPU_THREADS=6`), no GPU; OpenMM 8.5.2 on the CPU platform. System: FKBP12 apo, 2 ps nvt, 2 ps npt, 10 ps production, seed 7, with GAFF2, with OpenFF, and with GAFF2 and `protocol.advanced.cutoff_nm: 1.0`.
  The change edits `md_run_orchestrator.py`, which `CLAUDE.md` section 5 freezes, on the owner's decision of 2026-10-05; no GROMACS code path and none of `execution_policy.py`, `simulation_engine.py`, `mdp_generator.py`, `*.mdp.j2`, `preparation_engine.py`, `solvation.py` or `protocol_identity*.py` is touched.
- **Result.** The cutoff is read from the serialized `NonbondedForce` of each run's `prep/system.xml`, not from a recorded setting.
  - **GAFF2:** `cutoff="1.2"`; the manifest's `execution.realization` has `nonbonded_cutoff_nm` 1.2 and `nonbonded_cutoff_source` "force-field policy (DD-136)"; `PROVENANCE.md` has "Non-bonded (OpenMM): PME, cutoff 1.2 nm (from force-field policy (DD-136))." The same run on `origin/main` (the `EV-BENCH-240` probe at `8162d2e`) had `cutoff="1"` and no mention of a cutoff in the manifest or the document.
  - **OpenFF:** `cutoff=".9"`; the manifest and the document say 0.9 nm, from the force-field policy.
  - **Declared:** with `protocol.advanced.cutoff_nm: 1.0` on GAFF2, `cutoff="1"`; the manifest has `nonbonded_cutoff_nm` 1.0 and `nonbonded_cutoff_source` "protocol.advanced.cutoff_nm", and the document says "cutoff 1.0 nm (from protocol.advanced.cutoff_nm)": the declaration wins and is attributed to the user.
  - **A run built before the change, resumed** (the probe was run on the version of the branch before the review; the pre-DD-325 and hint changes after it are covered by unit tests). The finished OpenMM workspace of the `EV-BENCH-240` probe (built on `8162d2e`: a 1.0 nm system, a record without a cutoff) was resumed in place with this branch. With the unchanged YAML (GAFF2, so 1.2 nm now) `md run --resume` exited 1: "openmm.nonbonded_cutoff_nm = 1.0" recorded against "= 1.2" this invocation, with the suggestion to declare `protocol.advanced.cutoff_nm: 1.0`, and the md5 of every file under `prep/` was identical afterwards. With `protocol.advanced.cutoff_nm: 1.0` declared it exited 0, logged "Reusing the prepared system", and `prep/` was again identical. Before this was added to the fingerprint the first resume would have been accepted and would have regenerated the system under the trajectory (shown by a unit-level check of the gate, not by running it).
  - **Unit tests:** 38 new. With a placeholder for the function the change adds, on a worktree of `318ccc8`, 24 fail and 14 pass; breaking the policy lookup fails 13, taking the cutoff out of the resume fingerprint fails 10, and dropping the handling of a record with no `openmm` key fails 1. Three DD-325 fixtures changed (their OpenMM configurations declare `cutoff_nm: 1.0`, see DD-330). One DD-301 assertion that pinned the superseded 1.0 nm default through `md run` now asserts 1.2 nm; the backend's own fallback of 1.0 nm is still pinned for a direct caller.
  - **Fast suite:** 5844 passed, 28 skipped, 110 deselected, exit 0, against 5806 passed on `318ccc8` (the 38 new tests).
- **Not shown.** A complex or the CHARMM family through a real OpenMM run (unit tests cover that the cutoff reaches the backend for every family); a GPU platform; any effect of the cutoff on an observable.
- **Where the evidence is.** `experiments/OPENMM_CAMPAIGN_2026-10/parity_probes/resume_probes/dd330_validation/` under the campaign directory named in `EV-BENCH-236`: the three configurations, the script, the `NonbondedForce` element of each system, the manifests and `PROVENANCE.md`, and the fast-suite output. Single copy on D:, outside version control.
- **Related:** DD-330, DD-136, DD-301, DD-306, DD-322, `EV-BENCH-233`, `EV-BENCH-234`, `EV-BENCH-240`.


## EV-BENCH-242: The five CLI log-surface fixes of DD-331 to DD-335, measured before and after through the real CLI, with the analysis output unchanged

- **Date:** 2026-10-06. **Source tree:** `origin/main` `318ccc8` (re-fetched at the start of this work; `origin/main` had not moved from the commit the audit measured) plus branch `fix/dd331-335-cli-log-surface`, which touches `engine.py`, `interaction_dataset.py`, `interactions_engine.py`, `plip_runner.py`, `screen_engine.py` and `cli/docking.py`. Every measurement below was taken on that base. `origin/main` then moved to `bfbb88c` (PR #350, DD-330, the OpenMM non-bonded cutoff) and was merged into the branch afterwards to resolve the append-only conflicts in this file, `DESIGN_DECISIONS.md`, `decisions/DESIGN_DECISIONS_part7.md` and `CHANGELOG.md`; DD-330 touches the OpenMM MD path and none of the six files above, so it cannot move these numbers, which were not re-taken. Every invocation ran as a subprocess (`python -m dock2md`, never `main()` called in-process, so no exit code is discarded) with `PYTHONPATH=<worktree>/src` and `PYTHONNOUSERSITE=1`. **Hardware:** this workstation, conda env `dock2md-ci`, Python 3.12.14, PLIP 3.0.0, Open Babel 3.1.0, RDKit 2025.9.5; load checked before each run and never above 2.3. No GROMACS or ACPYPE run; nothing written to `/mnt/c` or `/mnt/d`.
  No file of the `CLAUDE.md` section 5 freezes is in the diff: `mdp_generator.py`, `*.mdp.j2`, `protocol_identity*.py`, topology and restraint generation, `simulation_engine.py`, `execution_policy.py`, `md_resume.py` and `md_run_orchestrator.py` are all absent. DD-333 deliberately leaves `md_run_orchestrator`'s own DD-068 suppression in place rather than editing it.
- **Result.**
  - **DD-331, an `interactions` run whose every unit fails.** One compound, a receptor path that does not exist. Before: **exit 0**, an interactions CSV of one line (the header, no data rows), a summary CSV recording `status=failed`, and one `WARNING` as the only signal. After: **exit 1**, the message "no compound/pose was analyzed successfully -- 0 of 1 processed unit(s) produced a result", no traceback, and both CSVs still present with the `failed` row intact. The pre-existing `tests/integration/test_failure_isolation.py` (one succeeding and one failing compound through real PLIP) passes unchanged, which is the guard against the refusal firing on a partially-successful run.
  - **DD-332, a `batch` whose compounds fail individually.** Fourteen SMILES-derived ligands paired against one unrelated 28-heavy-atom pose, so atom correspondence cannot match; all fourteen failed with `MissingHeavyAtomError`, a `Dock2MDError` subclass. Before: **368 stderr lines, 14 tracebacks**, and the absolute checkout path in every frame. After: **144 stderr lines, 0 tracebacks, 0 occurrences of the install path**. Exit 1 both times — DD-263's "built nothing" refusal is untouched. The missing atoms are still named, now on the `ERROR` line itself rather than at the foot of a stack.
  - **DD-333, PLIP's own logging.** One compound through `interactions --complex-dir`. Before: **13 stderr lines, 8 of them PLIP's** ("PDB structure successfully read", "analyzing one ligand", "binding site atoms in vicinity (7.5 A max. dist: 96)", "protonated structure written to /tmp/dock2md_plip_bgr5f0nb/...", and four more) against 5 of Dock2MD's own. After: **6 lines**, none of them PLIP's. The announced protonated-structure directory was confirmed absent immediately after the run, with no `/tmp/dock2md_plip_*` remaining anywhere — the line named a file that no longer existed, which is why DD-333 closes the audit's finding #9 as well as #8. **The interactions and summary CSVs are byte-identical before and after** (`diff` clean on both), so this changed the log surface and nothing else. Confirmed through `screen` too, whose stage 1 reported its 12 interactions with no PLIP chatter.
  - **DD-334, the citation notice.** A real successful `screen` over the committed CID 3152 fixture. Before: the `Dependencies used (please cite)` line **twice**. After: **once**, on stdout, zero on stderr. With `--run-manifest` before: **four emissions across two channels** (two stdout, two stderr); after: **one**, on stdout, retaining the `full citation list:` form. A standalone `interactions` run printed it exactly once before and after.
  - **DD-335, `validate-config --quiet`.** Before: byte-identical output with and without the flag. After, on the shipped `workflow_minimal.yaml`: the `OK:` line without the flag, no output with it, exit 0 in both cases; on a config that fails validation, the full `Error:` line and exit 1 with the flag set.
  - **Fast suite:** `pytest -m "not slow"` on the final head: **5833 passed, 28 skipped, 110 deselected, exit 0**, including the 27 tests these five entries add. Three intermediate failures were found and fixed during the work and are worth recording because each was a real consequence rather than a flaky: `test_cli_contract.py`'s banned-wording net caught the word "scripts" in DD-335's first help text (reworded — the contract is right); and the two `_FakeInteractionsEngine` doubles in `test_screen_reference_selection_diagnostic.py` did not accept DD-334's new keyword (updated to track the real constructor). A fourth, `test_dd276_ligand_own_site_real.py`, was caused by DD-331 and is discussed there: it asserted `returncode == 0` for a wholly-refused `--quiet` run, which was the defect, and now asserts the property its own comment named.
- **Not shown.** No clean baseline suite was run on unmodified `318ccc8` in this session, so the 5833 is stated as the final figure plus a count of new tests, not as a delta against a measured baseline. Whether any user script depends on `interactions` exiting 0 for a wholly-failed run (the one behaviour change at the CLI boundary). Whether anything parses the citation line off stderr. A real docking or MD execution: `gmx`, `smina`, `gnina`, `rbdock` and `autodock4` are absent from this environment, so whether Dock2MD swallows `gmx mdrun`'s per-step chatter remains the largest unmeasured noise surface, exactly as the audit left it. PLIP's `WARNING` and `ERROR` records under DD-333's suppression. The audit's findings #3, #4, #6, #7, #12 and #14, and the `--quiet` half of #5, are deliberately not addressed: see each DD's "Not verified".
- **Where the evidence is.** `/home/mushakibbb/dock2md-logaudit/fix_verification_2026-10-06/`, beside the audit's own harness and its 130-row `artifacts/ledger.jsonl`: the before and after stderr of the DD-332 batch case, the before stderr of the DD-333 PLIP case, both DD-334 screen outputs, the final fast-suite output, and the script that rebuilds the DD-332 fixture. Outside version control, on `/`; the audit directory it joins is the record of the measurements these fixes answer.
- **Related:** DD-331, DD-332, DD-333, DD-334, DD-335, DD-263, DD-278, DD-060B, DD-068, DD-173, DD-276, DD-221.


## EV-BENCH-243: The CLI log-surface follow-ups of DD-336 to DD-341 and DN-024, with a real GROMACS run answering the audit's last open question

- **Date:** 2026-10-06. **Source tree:** `origin/main` `cc88483` (the merge of PR #351, DD-331 to DD-335) plus branch `fix/audit-followups-dd336`, which touches `validate_config.py`, `md_batch_config.py`, `cli/docking.py`, `cli/md.py`, `progress.py`, `chemistry.py`, `parser.py`, `cli/reconstruction.py`, `fingerprint_engine.py` and `screen_engine.py`. Every CLI invocation ran as a subprocess (`python -m dock2md`) with `PYTHONPATH=<worktree>/src` and `PYTHONNOUSERSITE=1`. **Hardware:** this workstation, conda env `dock2md-ci`, Python 3.12.14; **real GROMACS 2026.3** (`/usr/local/gromacs/bin/gmx`, mixed precision, GPU support disabled), MDAnalysis 2.10.0. Load checked before each run (0.6 to 1.5 against a self-imposed ceiling of 8); `--nt 8` per `CLAUDE.md` section 8; all output on `/` (909 GB free), nothing written to `/mnt/c` or `/mnt/d`.
  No file of the `CLAUDE.md` section 5 freezes is in the diff. `md_run_orchestrator.py` and `md_prepare_orchestrator.py` are deliberately untouched: DD-338's suppression went into `progress.py` precisely so that a presentational change would not require an infrastructure edit.
- **Result.**
  - **DN-024, the audit's largest open surface, answered twice and negatively.** By reading: all 24 real `subprocess` sites in `src/dock2md/` pass `capture_output=True` (a 25th apparent match is that string inside a comment), and no site re-emits captured output at INFO. By running: a complete real apo MD — preparation, EM, NVT, NPT, production, analysis, manifest — printed **22 lines in total** (12 stdout, 10 stderr), every one of them Dock2MD's own, while GROMACS wrote **700 lines** into `sim/production.log` and a 1.9 MB trajectory in that same run. **None of the 700 reached the terminal.** Probe: 1301-atom single-chain receptor (`examples/protein-ligand-basic/receptor.pdb`), GAFF2/amber14sb, cubic box at 1.0 nm, 2 ps NVT, 2 ps NPT, 10 ps production, seed 42, exit 0 in 201.6 s of MD.
  - **DD-338, `--quiet` on `md run`.** The same probe with `--quiet`: **stderr 10 lines -> 1**, stdout unchanged at 11 lines with every output path still printed and exit 0. The eight stage lines and the INFO citation line are gone; the one surviving line is MDAnalysis's own `netCDF4 is not available` warning, kept because `--quiet` keeps warnings.
  - **DD-336, `validate-config` and the MD-batch YAML.** Before, on the shipped `md_batch.yaml`: `auto` said it could not tell the kind, `--kind md` and `--kind workflow` each reported seven unknown keys. After: detected as `md-batch` and reported as `'ligand.reference' does not point to a real file ... reference_ligand.sdf`, exit 1 — the same thing `md batch` reports, and a real missing file rather than a spurious key complaint. The md, apo and workflow templates still detect as before.
  - **DD-337, a bad batch config.** Before: exit 1 with a full traceback, eight frames above the message. After: exit 1, `ERROR: Dock2MD failed: No batch mode is enabled -- exactly one of (...) must have 'enabled: true'`, **0 tracebacks, no internal paths**.
  - **DD-341, one cause stated once.** Fourteen compounds skipped for one cause: **32 stderr lines -> 20**, the shared cause printed once with all fourteen names listed, the fourteen live per-compound warnings retained with their specific `.sdf`/`.mol2` filenames. Note that the first attempt at this — grouping in the reporter alone — changed nothing, because the recorded reason embedded each compound's own identifier; that is what identified the real cause.
  - **DD-339 and DD-340** are wording and seam changes verified by unit test rather than by a measured line count; DD-340's 1000-line figure is the audit's arithmetic for a 500-compound screen, not something measured here.
  - **Unit tests:** **39 collected cases** across four files (parametrized cases counted as pytest collects them, which is the number `--collect-only` reports; an earlier revision of this entry said 29, counting test functions before the review-driven additions) (`test_dd336_...`, `test_dd337_...`, `test_dd338_md_quiet.py`, `test_dd339_341_failure_reporting.py`). The six test files most exposed to these changes (DD-278/DD-263 batch outcome, DD-199 regression, S7 ambiguity propagation, `test_md_batch.py`, symmetry RMSD) pass unchanged: 142 tests.
- **Not shown.** A real OpenMM run (GROMACS only). A large failing screen, so DD-340's effect is argued from the seam rather than measured. The `md prepare` half of DD-338 through a real run — the flag and the gate are unit-tested, and `md run` exercises the same `StageProgress`. Whether the probe's 22-line surface scales: a 10 ns production writes a much larger `md.log`, but the capture is structural rather than size-dependent. The two items DN-024 records and does not fix, both in frozen `md_run_orchestrator.py`.
- **Where the evidence is.** `/home/mushakibbb/dock2md-logaudit/gmx_probe_2026-10-06/`: the probe config (`run_tiny_apo.yaml`, and its `--quiet` twin), the receptor, the default and quiet stdout/stderr captures, and both complete `run_output*/` workspaces including `sim/production.log`, the manifest, `PROVENANCE.md` and the analysis report. Beside it, `fix_verification_2026-10-06/` holds the DD-331 to DD-335 captures. Outside version control, on `/`.
- **Related:** DD-336, DD-337, DD-338, DD-339, DD-340, DD-341, DN-024, DD-331, DD-332, DD-333, DD-334, DD-335, DD-249, DD-263, DD-278, DD-060B, DD-068, DD-069, DD-199, `EV-BENCH-242`.


## EV-BENCH-244: The MD log surface after DD-342 and DD-343, measured on real GROMACS and OpenMM runs, with OpenMM's surface measured for the first time

- **Date:** 2026-10-06. **Source tree:** `origin/main` `80fdd6d` (the merge of PR #352) plus branch `fix/md-log-surface-dd342`, which adds `third_party_logging.py` and `tests/unit/test_dd342_md_log_surface.py` and edits `cli/__init__.py` (one call) and `md_run_orchestrator.py` (one statement). The controls ran from the unmodified `a8e1cf2` tree (identical to `80fdd6d` for these files). Every invocation was `python -m dock2md md run` as a subprocess with `PYTHONPATH=<tree>/src` and `PYTHONNOUSERSITE=1`. **Hardware:** this workstation, conda env **`dock2md`** (Python 3.12.13; not `dock2md-ci`, which `EV-BENCH-243` used), **real GROMACS 2026.3** (mixed precision, no GPU), **OpenMM 8.5.2 on the CPU platform**, MDAnalysis 2.10.0, `netCDF4` absent. `--nt 8` for GROMACS; all output on `/`, nothing on `/mnt/c` or `/mnt/d`.
  The one frozen file in the diff, `md_run_orchestrator.py`, is edited on the owner's explicit request of 2026-10-06 (DD-343). No other `CLAUDE.md` section 5 file is touched.
- **Probe.** The `EV-BENCH-243` probe: 1301-atom single-chain apo receptor, GAFF2, cubic box at 1.0 nm, 2 ps NVT, 2 ps NPT, 10 ps production, seed 42, exit 0 on every run. The OpenMM config is the same file with `engine: openmm`, `thermodynamics` removed (it shells out to GROMACS and is refused for OpenMM by design), and `gmx_bin`/`nt` removed (ignored by OpenMM, DD-261). MD stage: GROMACS 158-165 s; OpenMM 832-894 s on the CPU platform.
- **Result.** Line counts, stdout / stderr:

  | run | before | after |
  |---|---|---|
  | GROMACS `md run` | 11 / 10 (same-env control) | **12 / 8** |
  | GROMACS `md run --quiet` | 11 / 1 (`EV-BENCH-243`, other env) | **12 / 0** |
  | OpenMM `md run` | 10 / 14 | **11 / 12** |
  | OpenMM `md run --quiet` | 10 / 5 | **11 / 4** |

  - **DD-342.** The `netCDF4 is not available` line is gone from every run. **A quiet GROMACS run now writes nothing to stderr.** A quiet OpenMM run still writes four lines, none of them this message (DN-025, below).
  - **DD-343.** `Dependencies used: ... (full citation list: <path>)` appears on **stdout exactly once** in all four "after" runs, including both `--quiet` ones, and on stderr in none. The text is unchanged.
  - **OpenMM's surface, measured for the first time, extends `DN-024`'s claim with one qualification — for the probed case only.** The probe is a single-chain **apo** run, so ligand parametrization (where `openmmforcefields` and OpenFF would speak) never ran: a complex or multi-chain OpenMM run was not measured. On this probe nothing from OpenMM, `openmmforcefields` or OpenFF reached the terminal; every line was Dock2MD's own or MDAnalysis's. **What did reach the user, under `--quiet` too, is two MDAnalysis `warnings`-module warnings** from the analysis stage — `PDB file is missing resid information` and a `DCDReader` deprecation notice, four lines. GROMACS runs print neither. Not fixed here; **DN-025** records why and the options. The resid warning should appear on every OpenMM run (every analysis reads the same `system.pdb`); the DCD one only where the analysis reads the raw `.dcd`, which `openmm_trajectory_preparation.py` replaces with a re-imaged `.xtc` whenever there is more than one chain or a ligand, so it is expected on single-chain apo runs only.
  - **A harness line inflated the earlier count.** `probe.out` from `EV-BENCH-243` ends with the shell harness's own `MD_EXIT=0`, so its "12 stdout" is 11 of the program's lines; `quiet.out` is 11. The table uses 11. `EV-BENCH-243` itself says 12 and is left as written.
  - **No scientific output changed.** For every "after" run against its same-environment baseline: the analysis CSVs (four for GROMACS, three for OpenMM) have the **same header and row count** (GROMACS 11/11/163/6 rows; OpenMM 10/10/163), and `run_manifest.json`, `PROVENANCE.md` and `CITATION.txt` are **identical once numbers, paths, the commit and timestamps are masked**. The one other difference is that a `--quiet` run's recorded `command_line` contains `--quiet`, as it should.
  - **Byte-identity was not the right test, and cannot be.** Two runs of *identical code and configuration* (controls A and B, `a8e1cf2`) differ in all four analysis CSVs and in the manifest. An independent review corrected the first version of this entry's explanation: the differing `gen-seed` values (`1342162911` against `-548493830`) are the **EM** stage's, which generates no velocities (`gen-vel: no`); NVT's generator used 42 in both runs. The real source is `ld-seed = -1`, which reseeds the stochastic v-rescale/c-rescale coupling on every run (`-1883377677` against `-84709409` in the two NVT logs) and which nothing in `src/` sets or records. That is a finding in its own right: `DN-026`. An after-run's CSVs differ from a control's by as much as the controls differ from each other. The structural comparison above is therefore the strongest claim the data support, and it is what is stated.
  - **Revert-proof.** Restoring `logger.info` in `md_run_orchestrator.py` fails exactly the three DD-343 test cases; removing the `install_third_party_log_filters()` call from `main()` fails exactly the one `main()` test. In both, the other cases pass.
  - **Unit tests:** 12 cases in `tests/unit/test_dd342_md_log_surface.py`; with the neighbouring suites that exercise the same code (`test_dd333_...`, `test_dd334_...`, `test_dd335_...`, `test_dd338_md_quiet.py`, `test_dd173_...`, `test_md_run_orchestrator_dispatch.py`, `test_dd098_md_provenance.py`, `test_cli_md_dispatch.py`), **106 passed, 9 skipped** (the skips need untracked data), `PYTHONPATH` set to this tree. The full fast suite was not run locally; CI is its gate (`docs/AI_GIT_POLICY.md`).
- **Not shown.**
  - OpenMM's CSVs are not byte-identical between before and after either, and **no OpenMM control pair was run**, so that difference is attributed to run-to-run nondeterminism by analogy with GROMACS and not by measurement. The structural comparison passes for OpenMM.
  - The `EV-BENCH-243` GROMACS quiet baseline (12 / 1) came from the other environment; the same-environment GROMACS control is the normal-mode one. The `--quiet` GROMACS before-number therefore rests on `EV-BENCH-243`, not on a same-environment rerun.
  - A dispatched or `--detach`ed run, where the citation line is printed on the remote side; the docking `run`, whose equivalent notice is still `logger.info` and was not changed; a GPU run; a long production run (the 10 ps probe is as in `EV-BENCH-243`).
  - Load was read before the OpenMM baseline (0.02), before the "after" batch (1.9, with a trailing 8.8 left by the preceding OpenMM run) and before the controls (a trailing 10.7, again from the preceding run, with no other heavy process in `ps`). The runs were sequential on an otherwise idle machine; the ceiling of 8 `EV-BENCH-243` used was not applied as a gate on the trailing averages.
- **Where the evidence is.** `/home/mushakibbb/dock2md-logaudit/gmx_probe_2026-10-06/` (`after*`, `ctrl_a*`, `ctrl_b*` streams and `run_output_after*`, `run_output_ctrl_*` workspaces beside the `EV-BENCH-243` ones) and `/home/mushakibbb/dock2md-logaudit/openmm_probe_2026-10-06/` (configs, receptor, `probe`/`quiet`/`after`/`after_quiet` streams, and the four workspaces). Outside version control, on `/`.
- **Review.** An independent Opus review of PR #353 found no defect in the code and corrected this entry (the `gen-seed` explanation, the quiet-stdout count, the scope of the OpenMM claims, three smaller figures), and its checks turned up two defects that predate the PR, filed as `DN-026` and `DN-027` and not fixed here. It also noted that no test goes through the real `python -m dock2md` entry point; the fresh-interpreter test calls the installer directly. The review showed that risk is negligible (MDAnalysis attaches a `NullHandler` to its own logger, and the root logger has no handler before `basicConfig`, so an import before `main()` swallows the record anyway), and it was not closed with a further test.
- **Follow-up (2026-10-07).** Auditing `DN-027` ran the real `WaterSiteAnalyzer` on the OpenMM probe's output and found 40% of its water oxygens share a resid; with a shared-resid reference and default anchoring it silently reports occupancy 0.00 against a truth of 1.00 (the exchange undercount is by reading, not demonstrated). It also found the capability cannot be enabled from YAML at all (`DN-028`), which makes the hazard latent. Recorded in those notes; not part of this PR's measured claims.
- **Related:** DD-342, DD-343, DN-024, DN-025, DN-026, DN-027, DN-028, DD-068, DD-124, DD-333, DD-334, DD-335, DD-338, `EV-BENCH-243`.


## EV-BENCH-246: `water_site` is enabled from YAML and refused for OpenMM at read time (DD-346); `ld-seed` is recorded in a real run's provenance and the frozen `mdp_generator.py` is code-identical (DD-347)

- **Date:** 2026-10-07. **Source tree:** branch `fix/owner-decisions-dn026-dn028`, on top of `fix/md-log-surface-dd342` (`6b5bca8`, which is `origin/main` `0bbbcf5` plus PR #353). Conda env `dock2md` (Python 3.12.13), real GROMACS 2026.3, MDAnalysis 2.10.0. Every CLI call ran as `python -m dock2md` with `PYTHONPATH=<worktree>/src` and `PYTHONNOUSERSITE=1`.
  Frozen-file contact, stated: `mdp_generator.py` has a **comment-only** edit (DD-347, owner's decision of 2026-10-07); `simulation_engine.py`, the `.mdp` templates and every other `CLAUDE.md` section 5 file are untouched.
- **Result.**
  - **DD-346, through the real CLI** (`validate-config`) on the two probe configs that requested `water_site` with its block. GROMACS: `Unknown key(s) ['water_site'] in 'analysis' section` before; `OK: ... is a valid md config.`, exit 0, after. OpenMM: the same unknown-key refusal before; after, exit 1 with `'analysis.capabilities' requested ['water_site'], which orchestrate a real GROMACS subprocess directly ... no OpenMM-native implementation exists yet (DD-124, DD-346)` and the usual Expected/Found/Suggestion block. The capability alone, with no block, is still refused naming `analysis.water_site.reference`.
  - **DD-346, the original gap reproduced.** Restoring the loader's old derived GROMACS-only set made the OpenMM refusal test fail with `DID NOT RAISE`: before this change an OpenMM config requesting the capability would have loaded. Removing `water_site` from the accepted `analysis` keys fails 9 of the 16 new tests.
  - **DD-347, a real GROMACS run** of the `EV-BENCH-243` probe on this tree, exit 0: `PROVENANCE.md` carries ``| `ld-seed` | -1 | -1 | -1 | -1 |`` for em, nvt, npt and production, and `run_manifest.json` holds the key four times. The run prints 12 stdout and 8 stderr lines, the same as the `EV-BENCH-244` "after" runs, so nothing else on the surface moved.
  - **DD-347, the frozen file.** `mdp_generator.py`'s AST (`ast.dump`, which excludes comments) is **identical** before and after the edit. The protocol-frozen, `.mdp`-generator, DD-098 provenance and replica suites pass unchanged (80 passed, 9 skipped for missing untracked data).
  - **Unit tests:** 16 cases in `tests/unit/test_dd346_water_site_yaml.py` (every one loads a real YAML file) and 5 in `tests/unit/test_dd347_ld_seed_provenance.py`; removing the `ld-seed` key fails exactly the three capture cases.
- **Not shown.** A real end-to-end `water_site` run (the capability is now configurable, not shown to work; `DD-344` fixed a separate defect in it and records the same gap). The value of `ld-seed` a run actually drew. Whether pinning `ld-seed` would make a run reproducible. The `ld-seed` row was checked on one GROMACS run, not on OpenMM (which has no `ld-seed`).
- **Where the evidence is.** `/home/mushakibbb/dock2md-logaudit/gmx_probe_2026-10-06/` (`dd347.out`, `dd347.err`, `run_output_dd347/`, the two `run_tiny_watersite*.yaml` configs) and `/home/mushakibbb/dock2md-logaudit/openmm_probe_2026-10-06/run_tiny_openmm_watersite.yaml`. Outside version control, on `/`.
- **Related:** DD-346, DD-347, DN-026, DN-028, DD-224, DD-344, DD-249, `EV-BENCH-244`.

## EV-BENCH-247: The DD-151 campaign evaluated: five v1 and five v2 replicas on each of five systems, read together for the first time; the hypothesised benefit of Protocol v2 is not shown

- **Date:** 2026-10-07. **Kind:** analysis of existing runs; no simulation was run. **Source tree:** branch `eval/dd151-replica-evaluation`; the specification and comparator were pushed as `2712473` (01:35 +06) before the comparator read any campaign run. **Inputs:** the 50 run workspaces the campaign manifest names (`experiments/dd151_v1_v2_experiment_manifest.yaml`), 45 read from `/mnt/d/Research_works/Dock2MD/Claude/experiments/` and five from `/home/mushakibbb/Gromacs/claude/experiments/` (the three earlier VAL-013 v1 replicas and VAL-010 v1 replicas 04 and 05, which exist only there). Every file read was written by `dock2md md run`: `analysis/trajectory/whole.xtc` and `whole.gro`, `prep/system.gro`, `analysis/interaction_occupancy.csv`, `analysis/thermodynamics.csv`, `run_manifest.json`. **Tool:** `validation/dd151_comparator.py`, conda env `dock2md`, MDAnalysis 2.10.0.
- **Result.** 50 of 50 runs scored, 101 frames each (1.0 ns production). Thresholds are DD-348's.
  - **Primary, ligand heavy-atom RMSD to the crystal pose, pocket C-alpha fit, nm** (per-run medians, then arm median and SD):
    - VAL-002: v1 0.061, 0.058, 0.070, 0.060, 0.067 (median 0.061, SD 0.005); v2 0.069, 0.062, 0.070, 0.060, 0.063 (0.063, 0.005). Not shown.
    - VAL-004: v1 0.098, 0.275, 0.356, 0.209, 0.115 (0.209, 0.108); v2 0.125, 0.159, 0.139, 0.095, 0.169 (0.139, 0.029). SD ratio 0.27. **Supports.**
    - VAL-005: v1 0.134, 0.199, 0.111, 0.129, 0.188 (0.134, 0.039); v2 0.084, 0.102, 0.082, 0.097, 0.177 (0.097, 0.039). Not shown.
    - VAL-010: v1 0.206, 0.183, 0.275, 0.248, 0.100 (0.206, 0.068); v2 0.104, 0.195, 0.150, 0.143, 0.085 (0.143, 0.043). SD ratio 0.63. Not shown.
    - VAL-013: v1 0.115, 0.173, 0.231, 0.190, 0.183 (0.183, 0.042); v2 0.281, 0.342, 0.258, 0.255, 0.243 (0.258, 0.039). Median +0.074. **Worse.**
  - Across systems: 1 supports, 1 worse, 3 not shown. Spread lower under v2 in 4 of 5 (one-sided sign test p = 0.1875; the floor at five systems is 0.031).
  - **Seed-paired runs** (v2 minus v1, nm): VAL-002 +0.011, -0.008, +0.011, -0.007; VAL-004 -0.150, -0.196, -0.071, -0.021; VAL-005 -0.115, -0.009, -0.048, -0.091; VAL-010 -0.079, -0.081, -0.097, +0.043; VAL-013 +0.108, +0.110, +0.067, +0.072.
  - **Sensitivity, every C-alpha as the fitting set:** the readings are the same except VAL-013, whose difference is +0.046 nm and reads "not shown".
  - **Secondary, occupancy of each system's known contact** (five v1 runs; five v2 runs): GLN102 hydrogen bond, VAL-002: 0.96, 0.99, 1.00, 0.99, 0.99; 0.76, 0.99, 0.73, 0.96, 1.00. ASP27 salt bridge, VAL-004: 1.00 in all ten. PHE295 hydrogen bond, VAL-010: 1.00, 1.00, 0.99, 1.00, 0.74; 1.00, 0.99, 0.86, 0.01, 0.97. TYR337 hydrogen bond, VAL-010: 1.00, 1.00, 0.88, 1.00, 0.35; 0.18, 0.66, 0.16, 0.46, 0.43. HIS222 hydrogen bond, VAL-013: 0.30, 0.45, 0.78, 0.97, 0.02; 0.00, 0.23, 0.92, 0.06, 0.00. HIS94/96/119 metal coordination, VAL-005: reported by no run. Occupancy moves less under v2 for one contact of the five that vary (TYR337), and that contact's occupancy is lower under v2.
  - **Mechanistic, start of production.** Arm-median density drift (first 100 ps against 500 ps onward), kg/m^3, v1 then v2: VAL-002 0.113, 0.202; VAL-004 0.417, 0.411; VAL-005 0.204, 0.603; VAL-010 0.394, 0.252; VAL-013 0.602, 0.382. Arm-median offset of mean temperature from 300 K over the first 100 ps: under 0.2 K in either arm of every system. No system clearly improves; both protocols start production equilibrated by this measure.
  - **Consistency with an earlier record.** The campaign manifest quotes HIS222 occupancies of 29.7, 44.6, 78.2 and 97.0 percent for the four earlier VAL-013 v1 runs; the comparator reads 0.30, 0.45, 0.78 and 0.97 from the same runs' files.
  - **Independent recomputation:** MDAnalysis's `rms.RMSD` class gives the same primary value to 1e-8 nm on three runs, two of them the campaign's extremes.
- **Not shown.** That v2 is worse in general: it is closer to the crystal pose in three systems and equal in one. That VAL-013's result is about the protocol and not about a pocket missing its cofactor (stripped in every run of both arms). Anything about runs longer than 1.0 ns. A symmetry-corrected RMSD. The zinc-coordinating triad of VAL-005, which the package's interaction output does not report at all. The thresholds' robustness: they were fixed before the comparison and after the runs, by the analyst, and one reading (VAL-013) turns on the superposition.
- **Deviation.** The first run scored 44 of 50: the comparator did not know the multi-replica layout, in which `run_manifest.json` and `prep/` sit beside the `replica_NN/` directories. Fixed after results were visible; the 44 runs' values are identical before and after. Detail in DD-348's addendum.
- **Where the evidence is.** `experiments/dd151_v1_v2_evaluation.json` (tracked): every run's endpoint values, path, seed and whether it pre-dates the campaign, the per-system summaries and the thresholds. Regenerate with `python validation/dd151_comparator.py --experiments-root <root> [--experiments-root <root>] --output <file>`. The run workspaces are outside version control.
- **Related:** DD-348, DD-151, DD-157, DN-019, DD-200.

## EV-BENCH-245: Per-pose cost of reconstruction and PLIP in `dock2md screen`, harvested from 64 real run manifests of the DEKOIS campaign (partly answers EV-LIMIT-018)

- **Date:** 2026-10-07. **Kind:** a read-only harvest, not a new run. `benchmark/harvest_screen_timings.py` reads `interactions_stage.stage_timings_seconds` and `funnel` from every `run_manifest.json` under `/mnt/d/Research_works/Dock2MD/benchmark_data/campaign/DEKOIS/<target>/{screen_out,screen_out_multipose,gnina_screen_out}/`. Those manifests were written by `dock2md screen` itself during the DEKOIS campaign (August to September 2026). No docking, reconstruction or PLIP was run for this entry. **Hardware of the original runs,** from the manifests: this workstation, WSL2, x86_64, `cpu_count` 14, Python 3.12.13, PLIP 3.0.0, RDKit 2025.9.5.
- **What the numbers are.** `StageTimer` wraps each pose's reconstruction and each pose's PLIP call with `time.perf_counter()` in the parent process (`run_manifest.py`, `interactions_engine.py`), so a stage total is wall-clock seconds summed over poses on one core. Seconds per pose below are stage totals divided by poses reconstructed.
- **Result.**
  - **Vina, one pose per compound** (22 targets, 8,795 poses, commits `8dbc52c` and `b59c83d`): 0.416 s per pose pooled, which is about 8,650 poses per hour on one core. Reconstruction 29.4% of the time, PLIP 70.5%.
  - **Vina, all poses per compound** (21 targets, 70,965 poses, commits `715f742` and `76d0aba`): 0.510 s per pose pooled, about 7,060 poses per hour. Reconstruction 25.1%, PLIP 74.5%.
  - **GNINA, one pose per compound** (21 targets, 8,087 poses; these manifests record no commit): 0.464 s per pose pooled, about 7,750 poses per hour. Reconstruction 26.9%, PLIP 73.0%.
  - **Spread between targets, seconds per pose** (median, mean, standard deviation, minimum, maximum over targets). Reconstruction: 0.105, 0.122, 0.045, 0.070, 0.244 single-pose; 0.106, 0.129, 0.059, 0.077, 0.333 multi-pose. PLIP: 0.230, 0.293, 0.209, 0.127, 1.068 single-pose; 0.289, 0.380, 0.300, 0.154, 1.588 multi-pose.
  - **PLIP is the dominant stage in all three sets, and its cost is target-dependent.** `pygl-out` is the slowest target in every set (1.07 to 1.59 s per pose for PLIP), `mdm2` the fastest (0.13 to 0.15). Reconstruction varies 3- to 4-fold between targets, PLIP 8- to 10-fold.
  - **Cost per pose did not fall with scale.** The multi-pose runs are about eight times the size of the single-pose runs and cost 0.51 against 0.42 s per pose.
  - Fingerprint construction and summary analysis together are under 0.5% of the time in every set.
- **Not shown.**
  - **Docking is not here.** It is not in the manifest. A note beside the campaign data (`CAMPAIGN_COST_FRAMING.md`, outside version control) parses 1,366 and 2,731 s of Vina wall time for two 401-compound targets from a log, 12 to 15 times the screening cost; that was not re-derived for this entry and covers two targets.
  - **Whether the machine was otherwise idle.** The multi-pose set was driven by a script named `rescreen_multipose_concurrent.py`, so targets may have overlapped, and other work on this workstation in that period is not recorded. These are costs as incurred, not best-case costs.
  - **One code version.** The runs span at least four commits, all before the output-layout and Open Babel changes of late September. Nothing here says the current `main` costs the same.
  - **The other stages EV-LIMIT-018's protocol names:** reference-ligand resolution, hydrogen optimization as its own stage, temporary serialization and PubChem retrieval (cold against cached) have no separate timer and are inside "reconstruction" or absent. The 100- and 1,000-pose scales of that protocol were not run; the scales here are about 400 and about 3,400 poses per target.
  - **MD throughput.** Nothing here concerns `md run`; per-run ns/day figures are in `validation/corpus.yaml`.
  - The multi-pose set records 4,815 poses discovered and not reconstructed (the single-pose sets: 25 and 1). Followed up the same day from each target's `interactions.summary.csv`: 4,801 of the 4,815 carry the message `Pose N not found in '<file>'`, because the campaign's multi-pose script asked for nine poses of every compound and Vina wrote fewer for some. Of 576 such files re-read, all 576 hold fewer `MODEL` records than the pose asked for. They are requests for poses that do not exist, counted by the funnel as discovered and as reconstruction failures; they are not failed reconstructions. The other 14 are (`Missing docking heavy atoms`), 0.02 percent of the poses that exist. Whether a requested-but-absent pose should count as "discovered" is a question about the funnel's wording and was not pursued.
- **Where the evidence is.** `benchmark/data/throughput/screen_stage_timings.json` (tracked): every run's counts, stage seconds, commit and platform, and the summary above. Regenerate with `python benchmark/harvest_screen_timings.py <campaign_root> --output <file>`. The manifests themselves are on `D:`, outside version control.
- **Related:** EV-LIMIT-018, EV-PERF-001, DD-197, DD-198.

## EV-BENCH-248: A controlled timing of `dock2md dock` and `dock2md screen` on DEKOIS thrombin at two library sizes, 8 workers (the executed form of EV-LIMIT-018's protocol, one target)

- **Date:** 2026-10-07. **Kind:** a new run through the CLI. `benchmark/run_throughput_benchmark.py` ran `python -m dock2md dock` once and `python -m dock2md screen` repeatedly on the DEKOIS thrombin library (400 compounds and the crystal reference), at 100 compounds and at all 401, with the DEKOIS campaign's docking settings (Vina 1.2.5, box padding 4 around the crystal ligand, embedding seed 20260820, `--workers 8`). The process was pinned to eight cores with `taskset -c 0-7`. **Source tree:** this branch at `aac1726` when started (`5b051f3` by the second docking run, after the driver itself was committed); `src/` is identical to `origin/main` at `d8bdecd`. **Hardware:** this workstation, WSL2, x86_64, `cpu_count` 14, Python 3.12.13.
- **What the numbers are.** Wall time is `time.perf_counter()` around each CLI call; CPU time is the children's `getrusage` user time. Stage seconds are the package's own `StageTimer` totals from `run_manifest.json`, as in EV-BENCH-245.
- **Result, docking** (run once per size).
  - **401 compounds: 16,385 s wall (4 h 33 min), 40.9 s per compound.** 109,737 CPU-seconds, which is 274 CPU-seconds per compound and 6.7 of the 8 cores busy on average. 401 of 401 docked, 3,606 poses written.
  - **100 compounds: 6,434 s wall, 64.3 s per compound.** 16,774 CPU-seconds, 2.6 cores busy on average. 100 of 100 docked, 898 poses.
  - **Docking time per compound is heavy-tailed, so the small library is the slower one per compound.** In the 100-compound run 73 compounds finished in the first hour and the last 4 took about 30 minutes, with most workers idle. Vina's own reliability check flags 120 of the 401 compounds as flexible (many rotatable bonds).
- **Result, screening** (mean of 3 runs for one pose per compound, of 2 runs for all poses).
  - **One pose per compound:** 401 poses in 115.1 s (113.9 to 116.0), 0.287 s per pose; 100 poses in 29.4 s (29.1 to 30.0), 0.294 s per pose.
  - **All poses:** 3,606 poses in 984 s (961 and 1,008), 0.273 s per pose; 898 poses in 253 s (251 and 254), 0.282 s per pose.
  - **Cost per pose is flat across a 36-fold range of pose counts** (0.27 to 0.29 s). Reconstruction is 0.086 to 0.090 s per pose and PLIP 0.155 to 0.170 s per pose in all four cases; PLIP is about two thirds of the timed stage total. The two timed stages account for 89% of wall time at 401 poses (102.9 of 116.0 s).
  - **Screening ran on one core.** CPU time is 86% of wall time in every screening run; the driver passed no worker count to `screen`, so whether `screen` can use more was not tested.
  - **Docking is about 140 times the cost of screening its top poses** on this target at 401 compounds (16,385 s against 115 s), and about 17 times the cost of screening all nine poses.
  - Reconstruction failed for 3 of 3,609 poses in the all-pose runs (2 of 900 at the small size), the same poses in both repeats; none failed with one pose per compound. PLIP failed for none.
- **Not shown.**
  - **One target.** Docking cost depends strongly on the target: the campaign's own pose files (written 2026-08-21 and 08-22, same command line) span about 2,150 s for `cox2`, 2,710 s for `p38-alpha`, 10,030 s for thrombin and 16,000 s for `hmgr`, each 401 compounds. Thrombin is at the slow end. No figure here is a package-wide docking rate.
  - **Why this thrombin run took 1.6 times the campaign's thrombin run** (16,385 s against a 10,030 s span of file times, same command line, same Vina version). The campaign run was not pinned to eight cores and ran from commit `b59c83d`; this one was pinned and ran from current source. Which of pinning, source changes since August, or the machine's state accounts for it was not examined. The campaign figure is a span of file modification times, not a measured wall time.
  - **An idle machine.** The one-minute load average was between 0.5 and 1.2 before every step, so roughly one core's worth of other work was present throughout. The run's clock times (started 02:19, finished 18:54 +06) are about nine hours longer than the sum of its measured steps; the machine appears to have been suspended during the screening phase. Repeats before and after agree to within 5%, so the measured wall times do not include that gap.
  - **Docking was run once per size.** There is no repeat and so no spread for the docking figures.
  - **The other stages and scales EV-LIMIT-018's protocol names.** PubChem retrieval, reference-ligand resolution and hydrogen optimization have no separate timer. A 1,000-compound library was not run. GNINA and the other engines were not run.
  - **MD throughput.** Nothing here concerns `md run`.
  - **A comparison with any other tool.** These are absolute costs of this package on this machine; they support no "N times faster" statement.
- **Where the evidence is.** `benchmark/data/throughput/controlled_run_thrombin.json` (tracked): every command, exit code, wall and CPU time, load average, stage seconds and funnel counts. Regenerate with `python benchmark/run_throughput_benchmark.py --target-dir <campaign>/thrombin --receptor <thrombin_protein.pdb> --work <scratch> --workers 8 --output <file>`. The docked poses and logs are in `~/dock2md-throughput-2026-10-07/run1/`, outside version control.
- **Related:** EV-LIMIT-018, EV-BENCH-245, EV-PERF-001.

## EV-BENCH-249: Experiment B executed: the production ranking against docking score on 20 DEKOIS targets (Vina), as frozen on 2026-08-20

- **Date:** 2026-10-07, on the owner's authorization of the same day. **Kind:** a re-rank of the frozen Vina dataset through the CLI; no docking. `benchmark/run_experiment_b.py --run-rank --evaluate --reference-path-check benchmark/data/experiment_b/reference_path_check.json` ran `dock2md rank` twice per target (42 calls) and then `benchmark/evaluate_enrichment.py --experiment B --require-frozen-dataset`. **Source tree:** `src/` and every Experiment B file identical to `origin/main` at `41f0d3c` (run from a branch at `67338a7` that differs from it only in other benchmark files). `PYTHONPATH` set to that tree; `dock2md` imported from it.
- **The two arms, unchanged from the frozen configs.** `baseline`: Vina docking score alone. `dock2md`: `weighted_rank_sum` of docking score (0.40) and `interaction_similarity` to the crystal ligand (0.60). `geometry:` stayed commented out, as Experiment A's result requires.
- **Population.** 21 targets in the pool. `p38-alpha` is void under DD-232's reference-path check and was excluded before ranking results were read. The other 20 passed every gate; each has 13 actives among 399 or 400 evaluable compounds. All 20 frozen datasets passed checksum verification (1,623 to 1,627 files each).
- **Result, primary endpoint (BEDROC, alpha = 20).** Median change, production minus baseline: **+0.075**, bootstrap 95% interval 0.018 to 0.118. Exact two-sided Wilcoxon signed-rank **p = 0.030**, N = 20. Better in 15 targets, worse in 5 (thrombin, alr2, igf1r, prkcq, vegfr1). Median BEDROC 0.150 for the baseline and 0.226 for the production ranking. The direction is the same under both tie policies.
- **Result, secondary endpoints.** EF at 5%: median change +1.54, interval 0.00 to 3.08, p = 0.035. EF at 1%: no change in 14 targets, p = 0.56. ROC AUC: median change +0.030, interval -0.030 to 0.089, p = 0.33.
- **Per target, BEDROC baseline then production.** thrombin 0.480, 0.326. cox2 0.821, 0.837. alr2 0.302, 0.144. bcl2 0.175, 0.259. er-beta 0.259, 0.537. erbb2 0.078, 0.254. gr 0.005, 0.090. hiv1pr 0.151, 0.284. hmgr 0.051, 0.459. igf1r 0.238, 0.199. itk 0.066, 0.088. jnk2 0.105, 0.126. mdm2 0.001, 0.058. parp-1 0.216, 0.319. pde5 0.033, 0.190. pnp 0.115, 0.267. prkcq 0.151, 0.096. pygl-out 0.214, 0.307. rock-1 0.077, 0.144. vegfr1 0.150, 0.118.
- **Not shown.**
  - **Anything about very early enrichment.** EF at 1% does not move, and ROC AUC does not move reliably. The gain is in the top few percent as BEDROC weighs it, not in the top four compounds.
  - **A large effect.** The absolute level stays low: the production ranking's median BEDROC is 0.226, and it is below 0.15 in eight targets.
  - **Independence from Validation D.** D2 against D0 (DD-197) asked nearly the same question on the same docking and was seen first: +0.090, p = 0.0023. The two differ in the reference (D2 used the docked reference pose, Experiment B the crystal pose) and in population (D2 included p38-alpha and excluded mdm2). Experiment B is the pre-specified test; it is not a second, independent confirmation.
  - **That interaction information beats a learned score.** Validation D found no gain from the same similarity term on top of GNINA CNNscore (D3 against D1).
  - **A benchmark free of DD-350.** Thrombin's fingerprints have insertion-coded residues merged at residue 0, so one of the 20 targets was computed from defective fingerprints. Thrombin is also the target with the largest loss; no causal link between the two is claimed or was tested. The result is preserved as executed: no ranking was recomputed, and Experiment B is not to be rerun until DD-350's fix is decided and a superseding thrombin dataset exists.
  - **A benchmark of the ranking as users would configure it by hand.** `interaction_similarity` rewards reproducing one reference ligand's contacts. DD-349 tests named residues against it.
- **Where the evidence is.** `benchmark/data/experiment_b/report_experiment_b.json` (tracked; the full report with each target's list of verified file paths replaced by its count). The full report, manifest, 42 ranking files and driver logs are in `~/dock2md-experiment-b-2026-10-07/`, outside version control.
- **Related:** DD-197, DD-230, DD-232, DD-349, DD-350, EV-BENCH-247.

## EV-BENCH-250: Named residues against interaction similarity on the Vina dataset, 19 DEKOIS targets: not better than similarity; the choice of residues matters (DD-349, exploratory)

- **Date:** 2026-10-07. **Kind:** a re-rank of the frozen Vina dataset; no docking. `benchmark/validation_d/run_residue_arms_on_vina.py --run`, after its specification (DD-349) was pushed at `fd0a987`. `src/` identical to `origin/main` at `41f0d3c`. The residue arms went through `dock2md rank` with a YAML config (`important_residue_coverage`, presence only, 0.40 docking score and 0.60 coverage).
- **Result.** Median BEDROC (alpha = 20) over 19 targets: docking score alone 0.151, similarity to the crystal ligand 0.254, literature residues 0.193, annotation residues (DD-198's sets) 0.154. Literature residues against similarity: better in 6 targets, worse in 13, median change -0.027 (95% interval -0.058 to 0.054), Wilcoxon p = 0.44. Literature residues against docking score: better in 11, worse in 8, median +0.034 (-0.019 to 0.076), p = 0.28. Annotation residues against similarity: better in 4, worse in 15. None of the four contrasts survives the corrected threshold of 0.0125. Both tie policies agree to within 0.005.
- **Second finding.** The literature sets outrank the annotation sets where the two differ in kind (thrombin 0.380 against 0.114, parp-1 0.447 against 0.154, igf1r 0.379 against 0.214), so DD-198's negative result is partly a result about its residue sets.
- **Not shown.** That named residues cannot beat similarity: the literature sets are one assistant's draft, unreviewed, on 13 actives per target, with presence-only coverage. That similarity is sufficient: it loses to docking score alone in 5 of 20 targets in Experiment B (EV-BENCH-249), and its reference fingerprints are mostly hydrophobic contacts weighted equally with polar ones. Exploratory throughout; the D0 to D4 results were known when the arms were specified.
- **Where the evidence is.** `benchmark/data/dd349/report_residue_arms.json`; the residue sets in `benchmark/validation_d/literature_hotspot_sites.json` and `curated_sites_resolved.json`. Full table and diagnostics in DD-349's addendum.
- **Related:** DD-349, DD-350, DD-193, DD-198, EV-BENCH-249.

## EV-BENCH-251: DD-351 on real data: DEKOIS thrombin re-screened with insertion codes preserved, beside the frozen dataset and an unfixed control

- **Date:** 2026-10-07. **Kind:** a re-screen of existing docked poses through the CLI; no docking. `python -m dock2md screen` with the campaign's own arguments (`--docking thrombin/poses_clean --ligand-dir thrombin/ligands --engine vina --reference-id REFLIG --reference-pose 1 --keep-complexes --summary-bundle --run-manifest --feature-schema-output`). **Fixed run:** this branch at `d4b81d9`, written to `thrombin/screen_out_dd351/` in the campaign tree. **Control:** `src/` of `origin/main` at `4ed204f`, written to scratch. `PYTHONPATH` set to the tree named in each case.
- **Result, the interaction table.** Frozen `screen_out/`: 3,283 rows, 620 at residue 0. Control: 3,289 rows, 622 at residue 0. Fixed: 3,266 rows, none at residue 0, 600 at an insertion-coded residue (Trp60D 332, Tyr60A 214, Glu97A 26, Lys60F 17, Arg221A 8, Pro60C 3). All 401 compounds reconstructed and analysed in every run.
- **Result, what PLIP had wrong.** Compared row by row on atom identifiers, frozen against fixed: 553 rows are the same contact with the residue restored; 52 salt bridges to "ASP 0" are absent after the fix with nothing in their place (salt bridges 118 to 68); 19 hydrophobic contacts with Tyr60A, 12 with Trp60D and 8 rows with Arg221A are new.
- **Result, thrombin's enrichment** (BEDROC, alpha = 20, Experiment B's two configurations, 400 compounds, 13 actives). Docking score alone 0.480 on all three datasets. Production ranking: 0.326 frozen, 0.325 control, 0.335 fixed.
- **Not shown.**
  - **That the defect caused thrombin's loss in Experiment B.** It did not: 0.335 is still well below 0.480.
  - **A revised Experiment B.** EV-BENCH-249 is unchanged and its pooled statistics were not recomputed.
  - **Exact reproducibility.** PLIP varies from run to run on an identical file (`EV-LIMIT-024`). Between the control and a fixed run, 3 rows on residues without insertion codes differ; two fixed runs gave 3,268 and 3,266 rows.
  - **Any other target.** Thrombin is the only campaign target with rows at residue 0.
- **Where the evidence is.** The superseding dataset: `/mnt/d/Research_works/Dock2MD/benchmark_data/campaign/DEKOIS/thrombin/screen_out_dd351/` (outside version control; `interactions.csv` sha256 `f5c6c55b853d812f10c565c64c972e13bf5334a8d208bc23857763ae638ff5d6`). The frozen dataset's `interactions.csv` is unchanged at sha256 `14c5623a322b23e1e35240815bcaa67d84f66ecbfc1ab843bfcefa5186512fc4`. Control, rankings and comparison scripts: `~/dock2md-dd351-thrombin/`.
- **Related:** DD-350, DD-351, EV-BENCH-249, EV-LIMIT-001, EV-LIMIT-024.

## EV-BENCH-252: Residue selection validated on thrombin after DD-351 and DD-352: insertion-coded residues are selected correctly in every consumer tried; a non-existent chain-qualified residue is accepted silently outside the docking box (DD-353)

- **Date:** 2026-10-08. **Kind:** runs through the CLI, one direct call of the box function on the full receptor, and one direct call of the receptor-preparation tool; no docking. **Source tree:** `origin/main` at `41081bd`, which carries DD-351 (#360) and the DD-352 implementation merged in #362; `PYTHONPATH` set to that tree. **Data:** the superseding thrombin dataset `thrombin/screen_out_dd351/` (EV-BENCH-251) and the DEKOIS thrombin receptor, whose chain H has ten residues numbered 60 (Leu60 and 60A to 60I).
- **Result, docking box** (`compute_residue_autobox`, padding 4 A, each with `H:189`). `H:60` and `H:LEU60`: the same box, 16 heavy atoms. `H:TRP60D`, `H:60D` and `h:trp60d`: the same box, 22 atoms. All ten residues numbered 60 named one by one: 99 atoms. `H:221A`: accepted. `H:TRP60` and `H:TYR60D`: refused, "(found LEU)" and "(found TRP)". `H:60Z`: refused, not found. `H:TRP60DD`: refused, malformed.
- **Result, ranking** (`dock2md rank`, `important_residue_coverage` over one residue; the count is compounds with coverage above 0, checked against the residue's rows in `interactions.csv`). `H:TRP60D` 247, truth 247. `TRP60D` without a chain 247, resolved to `H:TRP60D`. `h:trp60d` 247. `H:TYR60A` 166, truth 166. `H:ASP189` 53, truth 53. `H:LEU60` 0, truth 0.
- **Result, fingerprint filters** (`dock2md fingerprint`). No filter: 401 fingerprints, 32 residues, 247 with a Trp60D feature, none at residue 0. `--residues H:TRP60D`: 247 non-empty, one residue. `--residues h:trp60d H:ASP189`: 271 non-empty, two residues. `--exclude-residues H:TRP60D`: 31 residues, none Trp60D. `--require-features H:TRP60D:hydrophobic`: accepted.
- **Result, flexible docking** (`mk_prepare_receptor.py -f`, Meeko 0.7.1, the call the package makes). `H:60` makes Leu60 flexible and no other residue; `H:60D` Trp60D; `H:60A` Tyr60A.
- **Result, a number without a name.** `H:60D` is accepted by the docking box and by flexible docking, which take a number, and refused by ranking and the fingerprint filter, which require a residue name.
- **Not shown.**
  - **That a mistyped residue is caught.** Outside the docking box it is not, when it carries a chain: `H:TRP60`, `H:TYR60D` and `H:ASP999` are accepted by `rank` and score 0 for all 401 compounds; `--residues H:TRP60` returns 401 empty fingerprints. Filed as DD-353.
  - **That a user is told when a bare number leaves neighbours out.** `H:60` now selects Leu60 alone and says nothing about 60A to 60I. That is the behaviour DD-352 chose; a box recorded from `H:60` before DD-352 would have enclosed all ten.
  - **Flexible docking end to end.** Only the residue selection was run; Meeko's flexible-residue file writes `TRP H 60` without the insertion code, and what that does to reconstruction was not examined.
  - **Eligibility rules, `binding_site_coverage` and curated profiles** were not run through the CLI. They use the same resolver or parser, which is covered by unit tests.
  - **Any receptor but thrombin, and the MD path.**
- **Where the evidence is.** `~/dock2md-dd352-semantics/` (configs, rankings, logs), outside version control. `tests/unit/test_dd352_autobox_real_thrombin_pocket.py` pins the docking-box results on the thrombin pocket fixture.
- **Related:** DD-351, DD-352, DD-353, EV-BENCH-251.

## EV-BENCH-253: DD-353 fix re-checked on the EV-BENCH-252 thrombin dataset: a chain-qualified residue the receptor lacks is refused at config load; the fingerprint filters warn

- **Date:** 2026-10-08. **Kind:** CLI runs (`dock2md rank`, `dock2md fingerprint`), no docking. **Source tree:** branch `fix/dd353-chain-qualified-residue-check` on `origin/main` at `67ea9e9` plus the DD-353 change; `PYTHONPATH` set to that worktree's `src`, `dock2md.__file__` checked. **Data:** `thrombin/screen_out_dd351/interactions.csv` (EV-BENCH-251) and the DEKOIS thrombin receptor `protein/thrombin_protein.pdb`, the one the screen used.
- **Result, ranking.** The EV-BENCH-252 config with `important_residue_coverage` over `H:TRP60` and `--interactions` of that dataset: exit code 2 at config load, "residue 'H:TRP60' does not match the receptor: chain H residue 60 is LEU". Before the fix the same call exited 0 and scored 0 for all 401 compounds. The same config with `H:TRP60D`: exit 0, 401 ranked, 247 with `key_contact_satisfaction` above 0, the same count as EV-BENCH-252's truth.
- **Result, fingerprint.** `dock2md fingerprint --residues H:TRP60`: exit 0, a WARNING that the residue appears in no interaction row, 401 rows written as before. This command has no receptor, so it cannot refuse: a typo and a real residue no compound contacts look the same.
- **Result, tests.** `tests/unit/test_dd353_chain_qualified_residue_check.py` (15 tests). The full fast suite, `pytest -m "not slow" -n 4`: 6032 passed, 28 skipped. Five existing tests relied on the old behaviour and were changed (see DD-353).
- **Not shown.**
  - **`H:TYR60D` and `H:ASP999` through the CLI.** Pinned by unit tests on the same resolver, not rerun.
  - **The slow tier, the MD path, and any receptor but thrombin.**
  - **That a user is told when bare `H:60` leaves 60A to 60I out.** Still open (EV-BENCH-252).
  - **`rank` without `--receptor`.** No receptor, no check; the config then names no residue to resolve, or resolves a chainless one only with a receptor.
- **Where the evidence is.** `~/dock2md-dd353-check/` (configs, rankings, logs), outside version control.
- **Related:** DD-353, EV-BENCH-252, EV-BENCH-251.

## EV-BENCH-254: Validation D thrombin recomputed after DD-351: re-screening the GNINA table removes the residue-0 rows; the thrombin BEDROC of D2 and D3 moves by 0.034 and −0.010 against a same-tree control (labelled recomputation, pooled statistics not recomputed)

- **Date:** 2026-10-08. **Kind:** a re-screen of one target (GNINA, 389 poses) and a re-rank of thrombin only; no docking. **Source tree:** `origin/main` at `5fe5a5a` (carries DD-351 and DD-353), `PYTHONPATH` set to a worktree of it; `run_validation_d.py` was run from a scratch copy whose only change is `REPO_ROOT`, which hard-codes the canonical checkout. **Why:** EV-BENCH-251 re-screened the Vina table of thrombin only; `gnina_screen_out` (feeds D1, D3, D4) still had 599 of 3188 rows at residue 0 (the DD-350 signature). The survey found thrombin the only affected Validation D target (cox2 and pde5 each have one insertion-coded residue, 16 Å from the reference ligand, and no rows at residue 0).
- **Result, re-screen.** `dock2md screen --engine gnina --gnina-score cnnscore --reference-id REFLIG --reference-pose 1 --keep-complexes --summary-bundle --run-manifest --feature-schema-output` on `thrombin/gnina_poses_clean` (389 poses, `--ligand-dir thrombin/ligands`), into the new `thrombin/gnina_screen_out_dd351/`; 3 min 36 s. 3,171 interaction rows against 3,188; rows at residue 0: 599 before, 0 after; 579 rows carry an insertion code. Among rows on residues without an insertion code, 4 rows are only in the old table and 7 only in the new (PLIP varies run to run, EV-LIMIT-024), 2,585 are in both. `interactions.csv` sha256 `346e197d2a1547e6dd403f798521118585c84e3968de9a744a7235c5a296267d`. The flags are taken from DD-195 and the screen-out-dd351 manifest; the original command was not recorded in `gnina_screen_out`'s manifest, so equivalence rests on the row comparison above.
- **Result, thrombin BEDROC (alpha 20, pessimistic ties), 388 evaluable, 11 actives.** Same tree, same script, same configs, run twice: on the frozen tables (`screen_out`, `gnina_screen_out`) and on the corrected ones (`screen_out_dd351`, `gnina_screen_out_dd351`). Frozen: D0 0.5385, D1 0.5939, D2 0.2516, D3 0.2803. Corrected: D0 0.5385, D1 0.5939, D2 0.2856, D3 0.2700. D0 and D1 do not read residues and are unchanged, as they must be. The D2 minus D0 contrast for thrombin goes from −0.287 to −0.253; D3 minus D1 from −0.314 to −0.324.
- **Result, effect on the conclusions.** The bound in the survey (a corrected thrombin value anywhere in 0 to 0.8 leaves D2 versus D0 positive and D3 versus D1 null) now has the measured values inside it. The pooled 21-target statistics were **not** recomputed; this entry changes none of them.
- **Not shown.**
  - **That the published thrombin values reproduce.** The survey read 0.535 / 0.560 / 0.328 / 0.348 for D0 / D1 / D2 / D3 from the frozen `validation_d_report.json`; the same-tree control gives 0.5385 / 0.5939 / 0.2516 / 0.2803. The published file was not located on disk in this session, so the gap (source tree, evaluable set, or a different run) is unexplained. This is why the comparison above is against the control and not against the published numbers.
  - **D4.** `run_d4_rank.py` was not rerun on the corrected GNINA table; its curated residues are not insertion-coded.
  - **The permutation test and the 21-target pooling.**
  - **`screen_out_multipose`** (5,581 of 26,352 rows at residue 0) and the other defective thrombin tables, and whether any result cites them.
  - **The MD path and VAL-011.**
- **Where the evidence is.** `~/dock2md-dd351-thrombin-recompute/` and `~/dock2md-dd351-thrombin-frozen-control/` (configs, rankings, reports), `~/dock2md-dd351-gnina-rescreen.log`, `thrombin/gnina_screen_out_dd351/` on D:. Mirror roots `campaign/DEKOIS_thrombin_dd351_recompute` and `campaign/DEKOIS_thrombin_frozen_control` hold symlinks only. The survey is `~/dock2md-s1-2-insertion-code-survey-2026-10-08.md`. Frozen directories were not written.
- **Related:** DD-350, DD-351, DD-195, DD-197, EV-BENCH-251, EV-LIMIT-024.

- **Addendum, 2026-10-10 (EV-BENCH-256).** Two of the *Not shown* bullets above are now answered. **D4:** `run_d4_rank.py` was rerun on the corrected GNINA table and on the frozen one, same tree, same script; the thrombin D4 value is identical in both (BEDROC 0.1758 with the script's own population, 0.1870 with the reference excluded as in D0 to D3), because D4 reads only residues `H:ASP102`, `H:HIS57` and `H:SER195`, none insertion-coded. **`screen_out_multipose` and the other defective tables:** no result in `docs/`, the ledgers, `validation/`, `benchmark/` or the manuscript repository quotes a number computed from `screen_out_dd185_verify` or `screen_out_prefix184_baseline`; the only numbers computed from `screen_out_multipose` are DD-192, DD-193 and DD-194's, and those depend on residue identity. See EV-BENCH-256.

## EV-BENCH-255: The CHARMM-GUI OpenMM four-stage test and the DD-125 regression pass on the gap-free 3HTB job; the 4EY7 job is refused by DD-303, correctly, in 6 to 8 s

- **Date:** 2026-10-10. **Kind:** slow-tier pytest runs, CPU platform, no GPU. **Source tree:** branch `fix/openmm-charmm-gui-slow-test` off `origin/main` at `2f69618`, `PYTHONPATH` set to that worktree's `src`, `dock2md.__file__` checked; OpenMM 8.5.2, env `dock2md`. Fixtures symlinked from the canonical checkout (untracked): `charmm-gui/charmm-gui-8471736604` (4EY7, donepezil) and `3HTB_charmm-gui/charmm-gui-8539542692` (3HTB, JZ4).
- **Result, before.** On `origin/main`, `test_real_charmm_prep_and_full_simulation_all_four_stages` (4EY7 job) failed in 28 s with `PreparationError` from `prepare_charmm` (`openmm_backend.py:903`, raised at `:319`): `chain P PRO 258 -> ASN 265 (7.1 A); chain P ASP 494 -> PRO 498 (4.1 A)`. Its DD-125 reference computation (before preparation) passed.
- **Result, refusal.** `test_real_charmm_prep_refuses_val010_job_with_chain_gaps`: passed, 7.5 s and 5.8 s. CHARMM-GUI's `step1_pdbreader.psf` bonds both C-N pairs.
- **Result, four stages on 3HTB.** `test_real_charmm_prep_and_full_simulation_all_four_stages`: passed twice, 1870 s and 1528 s. In the first run, from file times: ligand conversion and preparation about 70 s (32,651 atoms), `em` (2000 iterations) about 19.5 min, `nvt`, `npt` and `production` (2 ps each) 3.1, 3.6 and 3.7 min. DD-125: ligand (22 atoms) to protein centre distance 1.0830 nm in the CHARMM-GUI PDB and 1.0832 nm in the prepared system.
- **Result, whole file.** `pytest -m slow tests/integration/test_openmm_backend.py`: 8 passed in 2159 s (36 min). `-m "not slow"`: 8 deselected. `-m slow` without the fixture directories: both CHARMM-GUI tests skip. `pytest -m "not slow" tests/integration/test_openmm_backend.py tests/unit -k openmm -n 4`: 257 passed in 95 s.
- **Result, `TER` route (probe, not a test).** A copy of the 4EY7 job with `TER` after residues 258 and 494 passes the gap check and is refused in 35 s at `addHydrogens`: PRO 258 matches no template, missing an external bond (no C-terminal OXT on this route). See DN-033.
- **Not shown.** Repeatability beyond two runs; GPU; `production.dcd` was 0 bytes after the 2 ps production (why was not examined; the reporting interval may exceed the run) and the test asserts only stage status and the checkpoint; the `TER` route past the first failing residue; whether the 4EY7 NaN flakiness of DD-090's addendum came from the bridged bonds.
- **Where the evidence is.** pytest outputs in the session scratch directory, outside version control.
- **Related:** DN-033, DD-090, DD-125, DD-303.

## EV-BENCH-256: Thrombin D4 does not move after the DD-351 re-screen (BEDROC 0.1758 on both tables, no compound changes rank); the three defective thrombin tables are cited by no number except DD-192, DD-193 and DD-194, which depend on residue identity

- **Date:** 2026-10-10. **Kind:** a re-rank of thrombin only on two tables, plus a read-only citation search; no docking, no screening. **Source tree:** `origin/main` at `ffedab8`, worktree `dock2md-d4-rerank`, `PYTHONPATH` set to its `src`, `dock2md.__file__` checked, env `dock2md`. **Why:** EV-BENCH-254 recomputed D0 to D3 on the corrected GNINA table and left D4 and the citations of the other defective tables open.
- **Result, D4 re-rank.** `benchmark/validation_d/run_d4_rank.py` (DD-198), run from two scratch copies of `benchmark/validation_d/` outside the repository, one against `campaign/DEKOIS_thrombin_dd351_recompute` (`thrombin/gnina_screen_out` resolves to `gnina_screen_out_dd351`, `interactions.csv` sha256 `346e197d2a1547e6dd403f798521118585c84e3968de9a744a7235c5a296267d`, checked) and one against `campaign/DEKOIS_thrombin_frozen_control` (resolves to the frozen `gnina_screen_out`, sha256 `2e39c76a721bb6333fab99a5cbb8b7bf278e867a7e51acd6fd2b603224337915`). Edits to the copies: in `run_d4_rank.py`, `REPO_SRC` (the committed value points at a removed `d4-cscs-impl` worktree, so the script as committed cannot start), `BASE`, and `targets = ["thrombin"]` in place of all targets; in `run_validation_d.py`, `DEFAULT_CAMPAIGN_ROOT` and `REPO_ROOT`. Curated site `H:ASP102, H:HIS57, H:SER195`. D1 rankings were seeded from `~/dock2md-dd351-thrombin-{recompute,frozen-control}/rankings`.
- **Result, thrombin D4, both tables.** With the population `run_d4_analysis.py` builds (389 evaluable, 12 actives; it passes no reference id, so the co-crystal ligand `REFLIG`, label 1, stays in): D4 BEDROC (alpha 20, pessimistic and optimistic ties equal) **0.1758** on the corrected table and **0.1758** on the frozen table; EF1% 0.000, EF5% 4.862, ROC AUC 0.696; D1 0.5599. With `REFLIG` excluded, which gives the 388 evaluable and 11 actives of EV-BENCH-254: D4 **0.1870** on both tables, EF5% 5.291, ROC AUC 0.721; D1 0.5939, the value of EV-BENCH-254. D4 minus D1 is −0.384 (389 population) and −0.407 (388 population) on both tables.
- **Result, why it does not move.** The two D4 ranking files have the same 389 compounds, and no compound differs in `curated_site_contact_score`, `aggregate_rank_value` or `final_rank` (0 of 389). The only column that differs between the two arms' files, for D1 and D4 alike, is `heavy_atom_count`, which the frozen table leaves empty and which no score reads; the D1 rank order and docking scores are identical, so the D1 files differ in sha256 (`f34d56d6…` against `67d9ffdf…`) and nothing else. PLIP's run-to-run row variation (EV-LIMIT-024) did not touch these three residues' contact counts.
- **Result, reproduction of the published value.** The manuscript's `RESULTS_D0_D4.md:145` gives thrombin D4 0.176 and D1 0.560, and `FIGURES_TABLES_VALIDATION.md:160-164` gives D4 EF1% 0.000, EF5% 4.862, ROC AUC 0.696 and D1 EF1% 24.312, EF5% 9.725, ROC AUC 0.846. All of these match the 389/12 run above to the printed digits (D1 0.5599, EF1% 24.3125, EF5% 9.725, AUC 0.8462). So the published D1 and D4 thrombin values were computed on a population that includes `REFLIG`, whereas the D0 to D3 control in EV-BENCH-254 excludes it (D1 0.5939). That explains the D1 part of the gap EV-BENCH-254 left unexplained (published D1 0.560 against control 0.5939); the D0, D2 and D3 parts (published 0.535, 0.328, 0.348) were not reproduced.
- **Result, citations of the defective thrombin tables.** Residue-0 rows, counted read-only: `screen_out_multipose/interactions.csv` 5,581 of 26,352; `screen_out_dd185_verify` 620 of 3,285; `screen_out_prefix184_baseline` 599 of 3,187 (the same as the pre-DD-351 canonical tables, 620 of 3,283 in `screen_out` and 599 of 3,188 in `gnina_screen_out`). Search of `docs/`, `validation/`, `benchmark/`, the ledgers and the manuscript repository at `c0b752c`:
  - `screen_out_dd185_verify`: no citation anywhere. Unaffected.
  - `screen_out_prefix184_baseline`: `docs/BENCHMARK_DESIGN.md:88` and `:368`, `benchmark/EXPERIMENT_A_RUNBOOK.md:62`, DD-184 (`DESIGN_DECISIONS_part5.md:2209`, `:2218`) and DD-185 (`:2615`). Each supports a statement that the directory exists and that its checksums verified (21 of 21 targets, zero mismatches). No number computed from its rows. Does not depend on residue identity. Unaffected.
  - `screen_out_multipose`, wall time: `benchmark/harvest_screen_timings.py:33` and `benchmark/data/throughput/screen_stage_timings.json:568,918`. Stage timings. Does not depend on residue identity. Unaffected.
  - `screen_out_multipose`, DD-192 (`:3496`, `:3539`) Phase 2A: within-compound pose RMSD (corpus median 8.23 Å, thrombin 8.39 Å) is computed from the pose files and does not depend on residue identity. The feature-union growth (pooled mean 0.394 to 0.718), the Phase 2B `T_pooled` table (`max@1%` 3.0, `max@5%` 16.0, `union@1%` 10.0, `union@5%` 13.0, and the optimistic bracket) and the per-target outside-band counts are computed from matched interaction features, which carry residue numbers; thrombin is one of the 21 targets. Depends on residue identity. Affected, not recomputed.
  - DD-193's residue-level ablation (`:4259` ff.; p values 0.0040, 0.0002, 0.0061, 0.0143 pessimistic) and DD-194's promotion and demotion table (`:4088`; `Delta_pooled` 6.56, 6.54, 9.82, 3.30 pessimistic) read the same table through the same feature builder. Depend on residue identity (DD-193 keys on `chain:resname+resnum`). Affected, not recomputed. Their headline, no tie-robust signal, is a negative, and the bound for how far one target's rows could move a 21-target pooled statistic was not worked out here.
  - DD-195 (`:4259`, `:4336`, `:4540`) names `screen_out_multipose/` only to say it was not touched, and that D0 and D2 rank pose 1 only. Unaffected.
  - Manuscript repository: no mention of `screen_out_multipose`, `screen_out_dd185_verify`, `screen_out_prefix184_baseline`, "multipose", DD-192, DD-193 or DD-194. Neither the manuscript nor any ledger entry quotes the DD-192 to DD-194 numbers.
- **Not shown.**
  - **Pooled statistics.** The 20-target D4 permutation test, Bonferroni and the pooled contrast were not recomputed; `run_d4_analysis.py` was not run. Only thrombin was evaluated.
  - **Other targets.** Only thrombin; no other target has residue-0 rows in the GNINA table (EV-BENCH-254), not rechecked.
  - **Why the published D0, D2 and D3 differ from the control.** Only D1 and D4 were reproduced.
  - **Whether the DD-192 to DD-194 conclusions change.** The three results are cited as affected, nothing was recomputed, and whether thrombin's rows move any pooled p value across a threshold is not known. The same applies to the unreviewed `validation_b_*` output files.
  - **That the `REFLIG` population difference is intended.** `run_d4_analysis.py` and `run_validation_d.py` treat the reference differently; which is right was not decided here (traced further in DD-355 / EV-BENCH-257).
  - **Citations outside the searched trees**, such as Drive archives, handoff files and unmerged branches.
- **Where the evidence is.** `~/dock2md-d4-thrombin-rerank-2026-10-10/{corrected,frozen}/` (scratch copies with `scratch_edits.diff`, `d4_rank.log`, `eval.log`, `eval_refexcl.log`, the D1 and D4 rankings, `thrombin_d4_eval*.json`) and the evaluation scripts `eval_thrombin_d4.py` and `eval_thrombin_d4_refexcl.py` in the same directory. Mirror roots under `campaign/` hold symlinks only; nothing under `DEKOIS/` was written.
- **Related:** EV-BENCH-254, DD-351, DD-198, DD-192, DD-193, DD-194, DD-195, DD-184, DD-185, EV-LIMIT-024.

## EV-BENCH-257: Manuscript number trace: the published Validation D thrombin values reproduce byte for byte from the source tree that made them, and differ from the current tree only by the co-crystal ligand counted as an active (DD-355); four further corrections; the UOX `ld-seed` read from archived `mdout.mdp`

- **Date:** 2026-10-10. **Kind:** read-only provenance trace; one re-rank of thrombin with an old source tree and one same-tree control of two targets, outputs outside every frozen directory; one Drive fetch. **Source trees:** `origin/main` at `ffedab8` (worktree, `PYTHONPATH` set, `dock2md.__file__` checked) for the current evaluator and the control; `git archive 5477d3d src` (branch `docs/validation-framework`, the canonical checkout's branch on 2026-08-26) for the reproduction.
- **Result, the published report is on disk.** `D0_D4_validation_archive/reports/validation_d_report.json` (sha256 `d8819f84…`) and all 104 rankings match `checksums/D0_D4_archive_sha256_manifest.txt`; `run_validation_d.py` on `main` has the manifest's sha256 (`f675ecc0…`). Thrombin: n_evaluable 389, n_actives 12; D0–D3 pessimistic BEDROC 0.53490, 0.55990, 0.32771, 0.34802.
- **Result, byte-for-byte reproduction.** `dock2md rank` from the `5477d3d` tree, with the EV-BENCH-254 control configurations and the frozen `screen_out` / `gnina_screen_out` tables, reproduces all four archived thrombin rankings byte for byte (`cmp`). That tree's `ranking.py` predates #29 (`ca69592`): no `is_reference_compound`, no `dscore`, and `gnina_execution_primary_score`, as in the archived header. Outputs: `~/dock2md-numtrace-thrombin-oldtree/`.
- **Result, the cause of the gap.** With the current evaluator: archived rankings as they are give the published values (389 / 12); with `REFLIG` excluded they give the EV-BENCH-254 control values (388 / 11: 0.5385 / 0.5939 / 0.2516 / 0.2803). The control's rankings give the published values with `REFLIG` kept. Over all 20 included targets, the published values are the "kept" values. Same-tree control on cox2 and pde5 (mirror root `campaign/DEKOIS_numtrace_control_2026-10-10`, symlinks only; outputs `~/dock2md-numtrace-control-cox2-pde5/`): cox2 published 0.8379 / 0.7986 / 0.9233 / 0.8508, control 0.8203 / 0.7769 / 0.9149 / 0.8346; pde5 published 0.0298 / 0.3637 / 0.1754 / 0.2681, control 0.0310 / 0.2946 / 0.1344 / 0.1886; the control's rankings with `REFLIG` kept reproduce the published values exactly. Recorded as DD-355.
- **Result, other corrections found in the trace.**
  - D4 − D1 sign count: `d4_report.json` per-target deltas are 11 negative and 8 positive. DD-198, the synthesis, `PUBLICATION_SCOPE.md` and the manuscript said 13 and 6 (DD-198's own table lists 8 positive rows). The pooled −0.123 and both p values are as reported.
  - Six per-target BEDROC values in the synthesis/manuscript table are 0.001 high from double rounding (p38-alpha D1 0.5125, alr2 D1 0.0985, parp-1 D3 0.5665, pygl-out D1 0.0295 and D3 0.2895, rock-1 D2 0.1655). Medians and every EF/ROC-AUC value (99 rows) match.
  - The manuscript said the 332 GNINA-unparseable compounds are absent from D1/D3/D4 but not D0/D2. The evaluable set is the intersection over all four arms, and every target has one evaluable count across arms, so they are absent from D0/D2 too.
  - The "up to 44 %" tie figure (DD-193) is itk (175/400) in `residue_level_ablation.json`, built on `screen_out_multipose`; thrombin there is 111/400 and was not recomputed after DD-351.
  - `EV-BENCH-232` already measured Arm 1's net charge under the declared Open Babel build (build-invariant, 115/115), but the manuscript still said it was unmeasured.
- **Result, UOX `ld-seed`.** The production `mdout.mdp` of all four UOX runs, fetched from Drive `d2m_archive` (`BROWSE_small_files/uox_production/0{1,2,3,4}_*/run_output/sim/mdout.mdp`, sha256 prefixes `c65bfc38`, `eb74c53c`, `dcdf8d5a`, `dd502959`, copies in `~/dock2md-numtrace-uox-mdp/`), reads `ld-seed = -1`, with `tcoupl = v-rescale` and `pcoupl = c-rescale`. The generated `production.mdp` and `nvt.mdp` have no `ld-seed` line, so the −1 is GROMACS's default. `gen-seed` is 20260903 for both R1 runs and 20260904 for both R2 runs. The runs' `run_manifest.json` records `dock2md_version` 0.2.0 and no git commit.
- **Result, CrossDocked2020 overlap.** The audit's count reproduces on a fresh download of `crossdocked_set_ids.txt` (5,844 lines): 17 exact PDB IDs, 4 protein-level (`THRB_HUMAN`, `MK14_HUMAN`, `GCR_HUMAN`, `POL_HV1*`). Over the analysed populations: 20 targets (D1, D3) 16 + 4; 19 targets (D4) 15 + 4.
- **Package commits.** Vina tables `8dbc52c` (run manifests); GNINA tables and all rankings record none. Validation F `e28a50b`; Validation G Stage 3 and comparator as in `EV-BENCH-230`/`231`; UOX unknown (version 0.2.0).
- **Not shown.** The pooled statistics with `REFLIG` excluded (deliberately not recomputed); the D4 tree's commit; the Validation G post-hoc subsets; UOX rows 2 and 4–17 re-read value by value (matched by artifact hash only); the pinned UOX source tree in `A_uox_core.tar.zst`; Validation A's commit.
- **Where the evidence is.** The directories above; the scratch evaluation script reads `run_validation_d.py`'s own functions. Manuscript-side table: `Dock2MD-manuscript/NUMBER_TRACE_2026-10-10.md`.
- **Related:** DD-355, DD-183, DD-197, DD-198, DD-193, `EV-BENCH-232`, `EV-BENCH-254`, `EV-BENCH-256`, DN-026.

## EV-BENCH-258: Validation D with the co-crystal ligand excluded on all 20 targets (labelled sensitivity analysis): D2 minus D0 moves from +0.090 (Wilcoxon p 0.0023) to +0.065 (p 0.0266, above the Bonferroni alpha 0.025) on the frozen tables and to p 0.0240 (below it) with the DD-351 thrombin table; D3 minus D1 stays null; D4 minus D1 Wilcoxon p 0.049 becomes 0.182

- **Date:** 2026-10-11. **Kind:** a labelled read-only sensitivity analysis, not a replacement of any published number: a re-rank of all 20 included targets on the frozen tables (80 `dock2md rank` calls per variant), the DD-197 analysis rerun, the D4 rank and analysis rerun; no docking, no screening, no frozen file written. **Source tree:** `origin/main` at `be19210` (worktree `dock2md-reflig-sens`, `PYTHONPATH` set to its `src`, `PYTHONNOUSERSITE=1`, `dock2md.__file__` checked to be inside the worktree, env `dock2md` first on `PATH`). **Why:** DD-355 records that the published Validation D numbers count `REFLIG` as an active and left the pooled statistics unrecomputed.
- **Method.** Two symlink-only mirror roots next to the real DEKOIS directory: `campaign/DEKOIS_reflig_sensitivity_A` (all 20 included targets plus mdm2, every entry a link to the frozen directory) and `..._B` (identical except that thrombin's `screen_out` and `gnina_screen_out` link to `screen_out_dd351` and `gnina_screen_out_dd351`). Variant A isolates the reference effect; variant B adds the DD-351 correction. A scratch copy of `benchmark/validation_d/` with `REPO_ROOT` changed to the worktree (the only difference; `run_validation_d.py` sha256 `f675ecc0…` before the edit) ran `python scratch_vd/run_validation_d.py --campaign-root <mirror> --config-dir scratch_vd/configs --out <dir> --targets <the 20 targets of the published report> --run-rank --analyze`, pinned to four cores with `nice`. Current main's engine marks `REFLIG` (`is_reference_compound`) in the D2 and D3 rankings and the evaluator drops it, so every target has one fewer evaluable compound and one fewer active. D4: scratch copies of `run_d4_rank.py` (`REPO_SRC`, `BASE`, output directory) and `run_d4_analysis.py` (`CAMPAIGN_ROOT`, `RANKING_DIR`, output path), D1 rankings taken from the variant's own D0 to D3 run, mdm2 ranked separately because the D4 analysis reads it. Scripts, logs, rankings and reports: `~/dock2md-reflig-sensitivity/` (`variant_A`, `variant_B`, `d4_A`, `d4_B`, `internal_check`, `scratch_*`).
- **Method validation.** (1) Variant A per-target values equal the earlier same-tree controls to every printed digit and every stored metric: thrombin 0.5385 / 0.5939 / 0.2516 / 0.2803 (388, 11) against the EV-BENCH-254 control, cox2 0.8203 / 0.7769 / 0.9149 / 0.8346 (388, 13) against the EV-BENCH-257 control (the two-target pre-run, `validate_A_thr_cox2`); the thrombin and cox2 ranking files are byte-identical to the control's. (2) Internal check: the archived 104-file ranking set's D0 to D3 files with the `REFLIG` row removed from each ranking and from `labels.csv` (`internal_check.py`) give the same per-target result as variant A on all 20 targets, 0 mismatches over every stored metric (BEDROC, EF1%, EF5%, ROC AUC, pessimistic and optimistic ties) and the same n_evaluable and n_actives. The pooled Wilcoxon statistic and p are identical in both (D2 minus D0 W 46, p 0.026642; D3 minus D1 W 87, p 0.52167). The permutation p of D3 minus D1 differs in the third decimal (0.9338 against 0.9356) and the observed pooled delta in the fifth; see Not shown, tie order. The two agree, so either may be trusted; variant A is the one reported because it is the current engine's own output. (3) The published values are recovered with `REFLIG` kept (EV-BENCH-257); not repeated here beyond D4, where the D4 analysis run with the reference kept reproduces the published report (19 targets, median −0.0808, W 46, p 0.0494, permutation p 1.0, 11 negative and 8 positive deltas).
- **Result, per target, D0 to D3 (BEDROC alpha 20, pessimistic ties; published to reference excluded, variant A).**

| Target | n/actives (published to excluded) | D0 | D1 | D2 | D3 |
|---|---|---|---|---|---|
| thrombin | 389/12 to 388/11 | 0.535 to 0.539 | 0.560 to 0.594 | 0.328 to 0.252 | 0.348 to 0.280 |
| p38-alpha | 381/14 to 380/13 | 0.209 to 0.123 | 0.512 to 0.460 | 0.420 to 0.357 | 0.359 to 0.289 |
| cox2 | 389/14 to 388/13 | 0.838 to 0.820 | 0.799 to 0.777 | 0.923 to 0.915 | 0.851 to 0.835 |
| alr2 | 386/14 to 385/13 | 0.284 to 0.297 | 0.098 to 0.001 | 0.206 to 0.130 | 0.132 to 0.038 |
| bcl2 | 397/14 to 396/13 | 0.205 to 0.175 | 0.344 to 0.362 | 0.230 to 0.152 | 0.275 to 0.235 |
| er-beta | 384/14 to 383/13 | 0.328 to 0.254 | 0.453 to 0.393 | 0.453 to 0.394 | 0.454 to 0.395 |
| erbb2 | 395/14 to 394/13 | 0.110 to 0.077 | 0.379 to 0.312 | 0.394 to 0.328 | 0.554 to 0.506 |
| gr | 379/14 to 378/13 | 0.102 to 0.004 | 0.136 to 0.041 | 0.176 to 0.085 | 0.187 to 0.098 |
| hiv1pr | 394/10 to 393/9 | 0.182 to 0.197 | 0.421 to 0.452 | 0.186 to 0.178 | 0.371 to 0.306 |
| hmgr | 399/14 to 398/13 | 0.050 to 0.051 | 0.718 to 0.693 | 0.500 to 0.464 | 0.731 to 0.702 |
| igf1r | 379/14 to 378/13 | 0.304 to 0.233 | 0.135 to 0.041 | 0.285 to 0.207 | 0.233 to 0.149 |
| itk | 386/14 to 385/13 | 0.078 to 0.065 | 0.308 to 0.233 | 0.200 to 0.113 | 0.268 to 0.188 |
| jnk2 | 379/14 to 378/13 | 0.189 to 0.100 | 0.196 to 0.108 | 0.191 to 0.103 | 0.187 to 0.098 |
| parp-1 | 377/13 to 376/12 | 0.223 to 0.226 | 0.589 to 0.572 | 0.481 to 0.421 | 0.566 to 0.522 |
| pde5 | 387/14 to 386/13 | 0.030 to 0.031 | 0.364 to 0.295 | 0.175 to 0.134 | 0.268 to 0.189 |
| pnp | 393/14 to 392/13 | 0.174 to 0.112 | 0.369 to 0.349 | 0.379 to 0.312 | 0.444 to 0.384 |
| prkcq | 376/14 to 375/13 | 0.223 to 0.138 | 0.249 to 0.167 | 0.233 to 0.148 | 0.175 to 0.084 |
| pygl-out | 391/14 to 390/13 | 0.200 to 0.210 | 0.029 to 0.001 | 0.488 to 0.491 | 0.289 to 0.212 |
| rock-1 | 379/13 to 378/12 | 0.070 to 0.073 | 0.197 to 0.104 | 0.165 to 0.118 | 0.204 to 0.112 |
| vegfr1 | 380/14 to 379/13 | 0.185 to 0.148 | 0.319 to 0.244 | 0.249 to 0.167 | 0.261 to 0.181 |

  Thrombin in variant B (DD-351 table and reference excluded): 0.5385 / 0.5939 / 0.2856 / 0.2700; every other target is the same as in variant A (same inputs).
- **Result, size of the per-target change (variant A minus published, 20 targets).** D0: min −0.098, median −0.024, max +0.015 (8 up). D1: −0.098, −0.063, +0.034 (3 up). D2: −0.090, −0.066, +0.003 (1 up). D3: −0.094, −0.074, −0.016 (0 up). Every target moves in every arm. The sign of the per-target D2 minus D0 delta flips on two targets (bcl2 +0.025 to −0.023, hiv1pr +0.004 to −0.019); the sign of D3 minus D1 flips on none. Positive D2 minus D0 deltas: 17 published, 15 excluded; D3 minus D1: 10 positive and 10 negative in both. No target fails a gate after the reference is removed (20 of 20 included); mdm2 stays excluded (gate 5: 3 actives of 366, as 4 of 367 before).
- **Result, pooled, D0 to D3 (20 targets; published / variant A, frozen tables / variant B, DD-351 thrombin).**
  - **D2 minus D0:** median delta +0.0903 / +0.0646 / +0.0646; bootstrap 95% interval [0.0171, 0.1756] / [0.0065, 0.1674] / [0.0065, 0.1674]; Wilcoxon W 27, 46, 45 and p 0.00233 / 0.02664 / 0.02395; permutation p 0.0 / 0.0 / 0.0 (10,000 permutations, seed 20260828); mean delta +0.107 / +0.080 / +0.082; Bonferroni p (the larger of the two) 0.00233 / 0.02664 / 0.02395 against alpha 0.025: **survives / does not survive / survives**.
  - **D3 minus D1:** median −0.0040 / −0.0045 / −0.0045; interval [−0.0536, 0.0424] / [−0.0732, 0.0362] / [−0.0732, 0.0362]; Wilcoxon W 100, 87, 87 and p 0.8695 / 0.5217 / 0.5217; permutation p 0.5203 / 0.9338 / 0.9428 (seed 20260829); mean delta −0.0006 / −0.0192 / −0.0201; Bonferroni p 0.8695 / 0.9338 / 0.9428: does not survive in any of the three, and the interval contains zero in all three.
  - **Verdicts.** The pre-specified D3 versus D1 null is unchanged. The pre-specified D2 versus D0 result **depends on the variant**: with the reference excluded and the frozen thrombin table it no longer survives the Bonferroni alpha (Wilcoxon p 0.0266, 0.0016 above alpha; W 46 against a threshold between 45 and 46); with the reference excluded and the DD-351 thrombin table it survives (p 0.0240, 0.0010 below alpha). The Wilcoxon statistic is discrete, so the whole difference between the two variants is one rank-sum unit, produced by thrombin's D2 value (0.2516 on the frozen table, 0.2856 on the corrected one). The permutation test is 0.0 in every case and never decides. The effect itself (median +0.065, 15 of 20 targets positive, interval excluding zero) is smaller than published (+0.090, 17 of 20) in both variants.
- **Result, D4 (19 targets, mdm2 excluded by gate 5 in every run).** `run_d4_analysis.py` does not exclude the reference: it takes the reference id from the D1 ranking, which does not mark one, so its population is 389 evaluable and 12 actives on thrombin (the published one). Run with `reference_id="REFLIG"` forced (a one-line scratch change, `run_d4_analysis_excl.py`), the population is 388 and 11. D4 minus D1, published / reference excluded (median, interval, W and p identical in variants A and B; the mean differs in the fourth decimal from tie order): median −0.0808 / +0.0059; interval [−0.2220, 0.0190] / [−0.1670, 0.0358]; Wilcoxon W 46, p 0.0494 / W 61, p 0.1819; permutation p 1.0 / 1.0 (seed 20260830); mean delta −0.1225 / −0.0988; negative and positive deltas 11 and 8 / 9 and 10; Bonferroni p 1.0 / 1.0, does not survive either way. The nominal Wilcoxon p below 0.05 no longer holds when the reference is excluded; the Bonferroni verdict is unchanged. The D4 rankings themselves still contain `REFLIG` as a ranked compound (the D4 path marks no reference), so D4 here changes the evaluation population only; D4 reads only residues without insertion codes, so the DD-351 table makes no difference (variant B equals variant A).
- **Not shown.**
  - **Tie order and seed.** `rank_order_for_arm` sorts a Python set, so the order of tied compounds in the permutation test and in the observed pooled delta depends on the hash seed. Rerunning the variant A analysis with `PYTHONHASHSEED` 0, 1, 2 gives D3 minus D1 permutation p 0.9362, 0.9352, 0.9371 (and 0.9338, 0.9356 in the two other runs); D2 minus D0 is 0.0 and the Wilcoxon values are identical in all runs. Wilcoxon and bootstrap seeds are unchanged from the published run. The published permutation p values carry the same noise; it was not measured for them.
  - **Tie policy.** Only the pessimistic policy is tabulated. Optimistic: D2 minus D0 median +0.0646 in A and B, Wilcoxon p 0.0266 (A) and 0.0215 (B), published 0.0023; D3 minus D1 p 0.5459, published 0.8695. Under the optimistic policy variant B also survives.
  - **Other targets' DD-351-type defects.** Only thrombin has a corrected GNINA table (EV-BENCH-254); the other 19 targets are on their frozen tables in both variants.
  - **Other validations.** Whether `REFLIG` or an equivalent reference compound is counted as an active in Validations A, B, F, G or the UOX benchmark was not examined; jnk2 is in D0 to D3 but not in D4 (no defensible curated site).
  - **The D2 minus D1 descriptive pass.** `d2_d1_descriptive_report.json` (archive) was computed with `REFLIG` kept (thrombin 389/12); not recomputed here. From variant A's per-target values it is median −0.028, 8 positive and 12 negative (published −0.024, 8 and 12).
  - **A D4 ranking with the reference marked.** Not produced; only the evaluation population was changed.
  - **Which analysis is the record.** Not decided; that is DD-355's owner decision. Nothing published was changed, and no manuscript number was edited.
- **Where the evidence is.** `~/dock2md-reflig-sensitivity/` (outside the repository); mirror roots `campaign/DEKOIS_reflig_sensitivity_A` and `_B` under `benchmark_data`. Variant A report sha256 prefix `962e5ec7`.
- **Related:** DD-355, DD-351, DD-197, DD-198, DD-183, `EV-BENCH-254`, `EV-BENCH-256`, `EV-BENCH-257`.

## EV-BENCH-259: Validation D's exploratory D2 minus D1 pass and the EF/ROC-AUC secondaries recomputed with the co-crystal ligand excluded (variant A of EV-BENCH-258): D2 minus D1 median −0.028, 8 positive and 12 negative (as executed −0.024, 8 and 12); secondaries agree with BEDROC in direction for D2 minus D0

- **Date:** 2026-10-11. **Kind:** read-only recomputation, descriptive only (no test is attached to D2 minus D1, as before). Follows DD-355's decision of 2026-10-11 (reference-excluded analysis primary), which listed this recomputation as open follow-up. No ranking, docking or screening; no frozen file written. **Code:** a scratch copy of `benchmark/validation_d/run_d2_d1_descriptive.py` identical to `origin/main` (`4c6e15a`) except three paths (`CAMPAIGN_ROOT` to the variant A mirror root `campaign/DEKOIS_reflig_sensitivity_A`, `RANKING_DIR` to a copy of variant A's 80 rankings plus its four mdm2 rankings, the output path), sha256 prefix `f4b895fc`; the evaluator copy (`evaluate_enrichment_reference.py`) is byte-identical to `origin/main`'s, and neither imports the `dock2md` package. Run with the `dock2md` env, `PYTHONNOUSERSITE=1`. Output: `~/dock2md-reflig-sensitivity/d2_d1_A_reflig_excluded/` (`d2_d1_descriptive_report.json`, sha256 prefix `627747f3`; `run.log`; `summary.txt` from `scripts/make_manuscript_tables.py`, prefix `edfdc570`, which reads the variant A, variant B, D4 and archived reports and also generated the manuscript's tables).
- **Method check.** The reference is taken from the D2 ranking, which the current engine marks, so `REFLIG` is out of every population: thrombin 388 evaluable and 11 actives (389 and 12 in the archived report); mdm2 fails gate 5 (3 actives); 20 of 21 targets included. The D1 and D2 metrics of all 20 targets equal variant A's `validation_d_report.json` (BEDROC, EF1%, EF5%, ROC AUC, pessimistic ties, n_evaluable, n_actives): 0 mismatches.
- **Result, D2 minus D1 (20 targets; reference excluded / as executed).** BEDROC median −0.0277 / −0.0239, mean −0.0364 / −0.0257, 8 positive and 12 negative in both; largest deltas pygl-out +0.490 / +0.458, thrombin −0.342 / −0.232, hiv1pr −0.273 / −0.235. EF5% median −1.49 / 0.00 (5 positive, 11 negative, 4 zero / 6, 9, 5); EF1% median 0.00 in both (2 positive, 9 negative / 2, 8); ROC AUC median +0.052 / +0.057 (14 positive in both).
- **Result, secondaries of the specified contrasts (per-target paired deltas, pessimistic ties; reference excluded / as executed).** D2 minus D0 (20): EF5% median +1.53 / +2.10 (13 higher, 3 lower / 14, 2); ROC AUC +0.030 / +0.031 (12 higher / 13); EF1% 0.00 in both (8 higher, 4 lower / 9, 1). D3 minus D1 (20): EF5% −0.74 / 0.00 (4 higher, 10 lower / 4, 7); ROC AUC +0.042 / +0.045 (13 higher in both). D4 minus D1 (19, from `d4_A/d4_report_reflig_excluded.json`): EF5% 0.00 in both (4 higher, 9 lower in both); ROC AUC −0.004 in both (9 higher, 10 lower); EF1% 0.00 / −6.71.
- **Also checked.** D4 minus D1's three largest losses with the reference excluded are cox2 −0.508, hmgr −0.482 and thrombin −0.407, then parp-1 −0.386 (as executed: cox2, hmgr, parp-1 −0.391, thrombin −0.384). D4 tie fractions 0 to 0.128 with the reference excluded (0.127 as executed), two targets with none.
- **Not shown.** No inferential test of any secondary metric or of D2 minus D1 (none is specified). Variant B (DD-351 thrombin tables) for D2 minus D1 and the secondaries: not computed. Optimistic ties: not tabulated. Medians of EF are dominated by ties at zero; counts are given beside them for that reason. A 2D-similarity-to-`REFLIG` baseline arm: not run.
- **Where it is used.** Dock2MD-manuscript `2e7fd37` (`RESULTS_D0_D4.md`, `FIGURES_TABLES_VALIDATION.md` Tables 2 and 3, `NUMBER_TRACE_2026-10-10.md`).
- **Related:** DD-355, `EV-BENCH-258`, DD-197, DD-198.

## EV-BENCH-260: DD-356 frame floor: frames after t = 0 are `nsteps // interval` on both engines (measured on toy runs), a production under two intervals is refused at config read through the CLI on both engines, the analysis guard refuses backend-written 0- and 1-frame trajectories, and no tracked config is newly refused

- **Date:** 2026-10-11. **Kind:** toy simulations (OpenMM, GROMACS), CLI refusals, a config sweep and test runs; no full MD run. **Source tree:** branch `fix/md-frame-guard` on `origin/main` at `0d47d5f` plus the DD-356 change, worktree `dock2md-frame-guard`, `PYTHONPATH` set to its `src`, `PYTHONNOUSERSITE=1`, `dock2md.__file__` checked, env `dock2md` (MDAnalysis 2.10.0, OpenMM 8.5.2), GROMACS 2026.3 at `/usr/local/gromacs`.
- **Result, OpenMM frame rule.** Eight argon atoms, Reference platform, 2 fs, `DCDReporter(interval 5000)`: nsteps 1000 gave a 0-byte file (MDAnalysis "premature EOF"); 5000 and 9999 gave 1 frame; 10000 gave 2; 15000 gave 3. This is `nsteps // interval`, with no frame at step 0, and agrees with DN-036's toy check.
- **Result, GROMACS frame rule.** A 1.8 nm SPC water box, `nstxout-compressed = 5`: nsteps 4 wrote 1 frame (step 0); 5 and 9 wrote 2 (steps 0, 5); 10 wrote 3; 15 wrote 4. That is `nsteps // interval + 1`, the extra frame being step 0, so the count after t = 0 is `nsteps // interval` as on OpenMM.
- **Result, config read through the CLI.** An apo GAFF2 config with only `production_length_ns` varied (10 ps default interval), `python -m dock2md validate-config`: 0.005 ns exit 1 ("would write 0 frame(s)"), 0.015 ns exit 1 ("1 frame(s)"), 0.02 ns exit 0, identically for `engine: gromacs` and `engine: openmm`. `python -m dock2md md run` on the 0.005 ns OpenMM config and `md run --complex ... --ligand ... --time 0.005 --engine openmm` both exit 1 before any preparation, naming the two settings and the fix (0.02 ns, or an interval of at most 2.5 ps; the quick path names `--time` only).
- **Result, analysis guard on backend-written files.** `require_analysable_frames` on the toy outputs above: OpenMM 1000/5000 (0 bytes) refused with "0 frame(s)", 5000/5000 refused with "1 frame(s)", 10000/5000 accepted (2); GROMACS nsteps 4 refused (1 frame), nsteps 5 accepted (2), nsteps 10 accepted (3). No offsets or lock file was written beside the trajectories.
- **Result, config sweep.** Every tracked `*.yaml`/`*.yml` with a `protocol:` block (75 blocks: the three shipped templates, the bundled examples, `validation/corpus.yaml`, `validation/protocol_v1_archive.yaml`, the committed experiment configs) gives 10 or more frames after t = 0 under the new count, so none is newly refused. The lowest: `examples/protein-ligand-basic/amber/project.yaml`, `examples/protein-only-apo/project.yaml` and `experiments/cross_ecosystem_donepezil/*.yaml` (25), `experiments/VAL-007_3HTB_charmm_gui/md_advanced_openmm.yaml` (10). Of the 75 top-level MD configs loaded through `load_md_workflow_config`, 37 load and 38 stop earlier on input files that are not in this checkout; none stops on DD-356.
- **Result, tests.** `tests/unit/test_dd356_production_frame_floor.py` (38 tests): 19 fail on the unchanged code (refusals and analyzer guards absent), all pass after. Fast suite `pytest -m "not slow" -n 4`: exit 0, 6075 passed, 26 skipped (339 s). Slow tier, single worker, `nice`: `test_md_cli_contract.py` (4 real end-to-end `md run`s, GROMACS: GAFF2 complex, complex-only input, apo, GPU refusal), `test_preparation_engine_apo.py` (2), `test_protocol_v2_real_execution.py` (1) and `test_analysis_engine_real.py` (6, run separately with its untracked inputs copied in; a first attempt run alongside the fast suite timed out in ACPYPE at fixture setup, 300 s, and was rerun alone): 13 passed, exit 0. `test_charmm_gui_gromacs.py` skipped 5 (fixture directory and force-field port not present). `test_openmm_backend.py` was not run: it never reaches the loader or the trajectory preparation.
- **Not shown.**
  - **An end-to-end `md run` reaching the analysis guard.** The config gate refuses first; the guard is reached only by an older workspace or a configuration built in code.
  - **DN-036's real T4 lysozyme workspaces** were not found on disk, so the old 0-byte workspace was not resumed under the new code.
  - **Complex-mode, CHARMM-GUI, GPU and `md batch` runs**, and the OpenMM resume duplicate-frame finding (DN-036), which DD-356 leaves out of scope.
- **Where the evidence is.** Toy scripts and outputs in the session scratch directory, not committed.
- **Related:** DD-356, DN-036, EV-BENCH-255.

## EV-BENCH-261: the Validation D scripts with the reference declared (DD-357) reproduce variant A of EV-BENCH-258 exactly and refuse every tested way of leaving the reference in

- **Date:** 2026-10-11. **Kind:** validation of a script change; read-only against frozen data (mirror root `campaign/DEKOIS_reflig_sensitivity_A`, every entry a symlink to the frozen DEKOIS directory; existing ranking sets read, never written); all outputs in a session scratch directory. No archived ranking or report touched. **Source tree:** worktree `dock2md-vd-scripts` on `fix/validation-d-reference-exclusion`, off `origin/main` `4c6e15a` (later fast-forwarded to `523546c`, a ledger-only change), with the DD-357 edits; `PYTHONPATH` its `src`, `PYTHONNOUSERSITE=1`, env `dock2md` first on `PATH`, `dock2md.__file__` inside the worktree. Each report's own `provenance` block records the same tree.
- **Re-rank, thrombin and cox2.** `run_validation_d.py --campaign-root <mirror A> --out <scratch> --targets thrombin cox2 --run-rank --analyze` (rc 0, 40 s): all eight rankings are byte-identical to `variant_A/rankings`; thrombin 388 evaluable / 11 actives, BEDROC D0 to D3 0.5385 / 0.5939 / 0.2516 / 0.2803; cox2 388 / 13, 0.8203 / 0.7769 / 0.9149 / 0.8346; every stored per-target field equals variant A's report.
- **Analyse only, all 20 targets.** `run_validation_d.py --analyze` (no `--run-rank`) on variant A's 80 rankings (rc 0, 6 min): per-target fields of all 20 targets and the whole `contrasts` block (Wilcoxon, bootstrap) identical to variant A's report; D2 minus D0 Bonferroni p 0.026642 (identical). The permutation block differs only by tie order: D3 minus D1 p 0.9392 against 0.9338, observed pooled deltas in the fourth decimal. Control: the `origin/main` `run_analysis` and the DD-357 one on the same rankings, both with `PYTHONHASHSEED=0`, give identical reports in every key (D3 minus D1 permutation p 0.9362, the seed-0 value EV-BENCH-258 recorded).
- **D4.** `run_d4_analysis.py --campaign-root <mirror A> --ranking-dir d4_A/rankings` (rc 0): every per-target field, the contrast (W 61, p 0.18187, 19 targets) and the Bonferroni block equal `d4_A/d4_report_reflig_excluded.json`, which forced the reference out by a scratch edit; permutation p 1.0 in both, observed delta −0.09874 against −0.09879 (tie order). Thrombin 388 / 11. `run_d4_rank.py --targets thrombin cox2` into scratch: both D4 rankings byte-identical to `d4_A/rankings`.
- **D2 minus D1.** `run_d2_d1_descriptive.py` on variant A's rankings, the 20 targets: thrombin 388 / 11, median −0.0277, mean −0.0364, 8 positive and 12 negative, as in `EV-BENCH-259`.
- **Refusals (each rc 2, no report written).** Scratch campaign root whose thrombin `labels.csv` is a copy with `XREF,1` appended, `--reference-id XREF`: D0 to D3 and D2 minus D1 refuse because D2/D3 mark `REFLIG`; D4 (no markers) refuses because `XREF` is labelled active but in no ranking. `--reference-id reflig` refuses (in neither labels nor rankings); `--reference-id ""` refuses. **Reference deliberately left in:** a scratch copy of the scripts whose `evaluable_set` no longer drops the reference makes all three scripts refuse on thrombin ("the evaluated population contains the declared reference 'REFLIG' (label 1)").
- **Synthetic mode.** `run_validation_d.py --synthetic-test` (rc 0): 3 of 3 targets included, 19 evaluable of 20 each (`REFLIG` excluded), provenance block present.
- **Tests.** `tests/unit/test_validation_d_reference_exclusion.py` (14 tests, synthetic 12-compound fixture, no real data). Fast suite `pytest -m "not slow" -n 4`: 6049 passed, 28 skipped.
- **Not shown.** Variant B and the archived (unmarked) ranking set were not re-run through the new scripts; no published table or manuscript number was regenerated; the hash-seed dependence of tie order is unchanged.
- **Where the evidence is.** `~/dock2md-vd-scripts-validation-2026-10-11/` (copied from the session scratch directory: the rankings and reports of the re-rank, analyse-only and D4 runs, the old-versus-new comparison scripts and logs, the negative-test roots), outside version control. The mirror root is `campaign/DEKOIS_reflig_sensitivity_A` (symlinks only). The reference values compared against are in `~/dock2md-reflig-sensitivity/` (EV-BENCH-258).
- **Related:** DD-357, DD-355, `EV-BENCH-258`, `EV-BENCH-259`.


## EV-BENCH-262: post-hoc, exploratory 2D-similarity-to-REFLIG baseline for Validation D: ECFP4 similarity to the co-crystal ligand beats D2 on the pooled median (D2 minus B1 median −0.063, interval [−0.161, −0.001]; D2 minus B2 −0.140, [−0.334, +0.012]), and both 2D arms beat D0 (B1 minus D0 +0.137, B2 minus D0 +0.205)

- **Date:** 2026-10-11. **Label: POST-HOC, EXPLORATORY.** The arms were conceived after the Validation D results were known; the specification, `DD-359`, was committed (`ef03773`) and the pipeline validated before any B contrast was computed. Read-only against frozen data (mirror root `campaign/DEKOIS_reflig_sensitivity_A`, symlinks only); no docking, no `screen_out*`, `gnina_screen_out*`, ranking or archive directory written. **Source tree:** `origin/main` at `2f8bede` plus this branch (merge `b63bd8c`, clean), `PYTHONPATH` set to the worktree `src`, `dock2md.__file__` checked to be inside it, `PYTHONNOUSERSITE=1`, `PYTHONHASHSEED=0`, env `dock2md` first on `PATH`. **Script:** `benchmark/validation_d/run_2d_similarity_baseline.py` (provenance block in the report: reference id, source commit, script checksums, package versions); unit test `tests/unit/test_validation_d_2d_similarity_baseline.py`.
- **Method.** As `DD-359`. D0 to D3 re-ranked by `run_validation_d.py --reference-id REFLIG --run-rank --analyze` from this tree on the 20 included targets (80 `dock2md rank` calls). B1: 0.40 average rank of the Vina docking score plus 0.60 average rank of the ECFP4 (Morgan radius 2, 2048 bits, no chirality) Tanimoto similarity to `REFLIG`, lower is better; B2: the similarity alone. Query: `<target>_ref.sdf` (hydrogens removed, sanitised; Tanimoto 1.0 to the `REFLIG` SMILES of `library.smi` on all 20 targets); library compounds from `library.smi` (no unparsable SMILES, none missing; 8,019 B scores, equal to the D2 population). `REFLIG` in the rank passes as in D2, then excluded from population and labels as in variant A; n_evaluable and n_actives equal variant A on every target. Same gates, BEDROC alpha 20, pessimistic ties, bootstrap (seed 20260818), exact Wilcoxon, permutation test (10,000, seeds 20261011 to 20261014), Bonferroni alpha 0.025 per contrast (0.0125 for a family of four also given).
- **Validation before B was read.** (1) D0 to D3 from this pipeline equal `~/dock2md-reflig-sensitivity/variant_A/validation_d_report.json` on all 140 compared fields (n_evaluable, n_actives, gate, all stored metrics of the four arms, both tie policies, 20 targets): thrombin D0 0.5385, D2 0.2516; cox2 0.8203, 0.9149; D2 minus D0 Wilcoxon W 46, p 0.026642. (2) B1's aggregate computed on D2's own `fingerprint_similarity` column reproduces D2's `aggregate_rank_value`, and the rank function reproduces `fingerprint_similarity_rank`, with 0 mismatches on all 20 targets. (3) `--validate-only` ran before the full run and computed no B contrast.
- **Result, per target (BEDROC alpha 20, pessimistic ties, reference excluded).**

| Target | n/actives | D0 | D2 | B1 | B2 |
|---|---|---|---|---|---|
| thrombin | 388/11 | 0.539 | 0.252 | 0.178 | 0.175 |
| p38-alpha | 380/13 | 0.123 | 0.357 | 0.364 | 0.420 |
| cox2 | 388/13 | 0.820 | 0.915 | 0.911 | 0.945 |
| alr2 | 385/13 | 0.297 | 0.130 | 0.594 | 0.471 |
| bcl2 | 396/13 | 0.175 | 0.152 | 0.323 | 0.548 |
| er-beta | 383/13 | 0.254 | 0.394 | 0.278 | 0.210 |
| erbb2 | 394/13 | 0.077 | 0.328 | 0.361 | 0.834 |
| gr | 378/13 | 0.004 | 0.085 | 0.190 | 0.412 |
| hiv1pr | 393/9 | 0.197 | 0.178 | 0.644 | 0.621 |
| hmgr | 398/13 | 0.051 | 0.464 | 0.683 | 1.000 |
| igf1r | 378/13 | 0.233 | 0.207 | 0.357 | 0.257 |
| itk | 385/13 | 0.065 | 0.113 | 0.032 | 0.043 |
| jnk2 | 378/13 | 0.100 | 0.103 | 0.148 | 0.105 |
| parp-1 | 376/12 | 0.226 | 0.421 | 0.180 | 0.212 |
| pde5 | 386/13 | 0.031 | 0.134 | 0.150 | 0.382 |
| pnp | 392/13 | 0.112 | 0.312 | 0.487 | 0.536 |
| prkcq | 375/13 | 0.138 | 0.148 | 0.090 | 0.082 |
| pygl-out | 390/13 | 0.210 | 0.491 | 0.757 | 0.890 |
| rock-1 | 378/12 | 0.073 | 0.118 | 0.198 | 0.093 |
| vegfr1 | 379/13 | 0.148 | 0.167 | 0.318 | 0.384 |

- **Result, pooled (20 targets; delta = second arm minus first; median, bootstrap 95% interval, Wilcoxon W and p, permutation p, positive/negative targets).**
  - **D2 minus B1 (primary):** −0.0626, [−0.1606, −0.0013], W 51, p 0.0441, permutation p 1.0 (one-sided, direction D2 better), 6 positive and 14 negative, mean −0.0886. Bonferroni p 1.0: does not clear 0.025 or 0.0125.
  - **D2 minus B2:** −0.1399, [−0.3338, +0.0115], W 42, p 0.0172, permutation p 1.0, 6 and 14, mean −0.1575. Bonferroni p 1.0: does not clear.
  - **B1 minus D0:** +0.1366, [+0.0688, +0.2620], W 26, p 0.0020, permutation p 0.0, 16 and 4, mean +0.168. Bonferroni p 0.0020: clears 0.025 and 0.0125.
  - **B2 minus D0:** +0.2049, [+0.0123, +0.3905], W 32, p 0.0049, permutation p 0.0, 15 and 5, mean +0.237. Bonferroni p 0.0049: clears both.
  - **D2 minus D0 (reference):** +0.0646, [+0.0065, +0.1674], W 46, p 0.0266, permutation p 0.0, 15 and 5, mean +0.080; Bonferroni p 0.0266, does not clear 0.025 (as `EV-BENCH-258`). Optimistic ties change no median by more than 0.005 and no Wilcoxon p at the printed precision.
- **Reading, by the rules fixed in `DD-359`.** Rule 3 applies to D2 minus B1: the interval excludes 0 on the negative side, so in this benchmark 2D similarity to the reference, blended with the docking score at D2's weights, ranks better than D2 on the pooled median (14 of 20 targets), and D2's gain over D0 is not specific to the interaction fingerprint. Rule 4 applies to B1 minus D0 and B2 minus D0: both intervals exclude 0 on the positive side, so 2D similarity alone gives a larger gain over docking than D2 does. Rule 5 ("D2 matches 2D similarity") is not met in the sense of an interval containing 0; the matching claim is not made, and the finding goes the other way. The strength is moderate and not corrected: the D2 minus B1 interval's upper end is −0.0013, the two-sided Wilcoxon p 0.044 is above the Bonferroni alpha 0.025, and the D2 minus B2 interval contains 0. The robust results are the two B-minus-D0 contrasts.
- **Not shown.**
  - **Why 2D similarity works here.** Not examined. The redocked co-crystal ligand is itself an active chemotype of the target and the benchmark's actives may include close analogues of it (B2 reaches BEDROC 1.000 on hmgr; the actives' similarity to `REFLIG` was not tabulated); how much of B's gain is analogue bias in the benchmark, which a prospective screen would not have, was not measured (no scaffold-split or similarity-capped analysis). The result therefore tests D2 against a baseline that this benchmark favours, and says nothing about performance on a library without close analogues of the reference.
  - **Other 2D baselines.** Count-based ECFP, atom pairs, MACCS, other radii, max-over-actives similarity (only the single reference is used, as D2 does) and a weight sweep for B1 were not run; by `DD-359` no such choice was made after the result.
  - **GNINA arms.** D1 and D3 are carried through the evaluation but not contrasted; no GNINA-based B arm.
  - **Tie order.** Permutation p values depend on `PYTHONHASHSEED` through `rank_order_for_arm` (`EV-BENCH-258`); fixed at 0 here. They are 0.0 or 1.0 and never decide anything.
  - **A matched-weight check.** Whether D2's 0.40/0.60 split is a good one for either term was not examined; B1 inherits it.
  - **Variant B (DD-351 thrombin table), D4 and the as-executed run.** Not repeated with the B arms.
  - **Statistical power.** Twenty targets; no equivalence margin; "interval contains zero" would have meant absence of evidence, not equivalence.
- **Where the evidence is.** `~/dock2md-2d-baseline-2026-10-11/` (outside the repository): `vd/` (D0 to D3 rankings and report from this tree), `validate_only/`, `b_run/baseline_2d_report.json` (sha256 prefix `1eb3909a`), logs. Mirror root `campaign/DEKOIS_reflig_sensitivity_A`.
- **Related:** DD-359, DD-355, DD-357, DD-197, `EV-BENCH-258`, `EV-BENCH-259`, `EV-BENCH-261`.
## EV-BENCH-263: DD-360: a `TER`-split copy of the 4EY7 CHARMM-GUI job, refused in `addHydrogens` before, prepares on OpenMM with CHARMM36's charged termini and completes all four stages without NaN

- **Date:** 2026-10-11 to 2026-10-12. **Kind:** one real OpenMM run (CPU platform, `OPENMM_CPU_THREADS=6`, `taskset -c 0-5`, `nice`) plus slow-tier pytest runs. **Source tree:** branch `fix/openmm-charmm-ter-gap` off `origin/main` `3bc7e43`, worktree `dock2md-charmm-ter`, `PYTHONPATH` set to its `src`, `dock2md.__file__` checked; OpenMM 8.5.2, openmmforcefields 0.16.0, env `dock2md`. **Input:** a scratch copy of the untracked `charmm-gui/charmm-gui-8471736604` (4EY7, donepezil) with `TER` inserted after PRO 258 and ASP 494 in `step1_pdbreader.pdb`, chain identifier kept; the fixture itself was not modified.
- **Result, before.** On `3bc7e43` the copy passes the gap check and is refused after 38 s: `residue PRO 258 (chain P) does not match any residue template ... missing 1 C atom ... contains a residue amber14 does not define` (reproduces DN-033 finding 1).
- **Result, preparation after.** `prepare_charmm` succeeds in 160 s: 87,528 atoms, net charge 0.0. `terminal_caps.json` lists `P:PRO258` and `P:ASP494`, nothing else. Per-residue charge from the System's `NonbondedForce`: GLU 4 0.0 (NTER plus side chain), PRO 258 −1.0 (CTER), ASN 265 +1.0 (NTER), ASP 494 −2.0 (CTER plus side chain), PRO 498 +1.0 (PROP), ALA 542 −1.0 (CHARMM-GUI's own CTER). On 46 heavy atoms copied from the job (`tests/unit/test_dd360_openmm_charmm_ter_split.py`), the added terminus has the same charges (C +0.34, O and OXT −0.67) and the same Lennard-Jones types as CHARMM-GUI's own C-terminus in the same file.
- **Result, simulation after.** With the four-stage test's protocol (`em_nsteps` 2000, 2 fs, h-bonds, NVT, NPT and production 2 ps each, seed 42), every stage is `completed`. Potential energy: NVT −1,320,586 to −1,256,256 kJ/mol, NPT −1,225,796 to −1,207,651, production −1,197,701 to −1,193,701. Temperature at 1 and 2 ps: NVT 189.7 and 253.0 K, NPT 276.6 and 289.1 K, production 294.3 and 298.3 K. Density 1.011 to 1.039 g/mL. All 87,528 positions finite after minimisation and after production. Stage wall times from file times: NVT about 12 min, NPT 14 min, production 13 min; the minimisation time is not reported, because the machine was suspended during it (the run's wall clock reads 87,316 s against a process elapsed time of about 72 min at the time minimisation was still running).
- **Result, tests.** `pytest -m slow -k charmm tests/integration/test_openmm_backend.py` (one worker, `nice`, cores 6-11): 3 passed in 3,800 s; the 3HTB four-stage test 3,574 s (slower than EV-BENCH-255's 1,528-1,870 s, sharing the machine with the run above), the 4EY7 refusal test 14 s, the new TER-split preparation test 211 s. `pytest -m "not slow" -n 4`: 6,103 passed, 25 skipped, 289 s.
- **Not shown.** One run, 2 ps per stage: the system integrates, nothing is shown about its dynamics or about the effect of the charged termini on the binding site. `production.dcd` is 0 bytes (2 ps is shorter than the default reporting interval; DD-356 now refuses such a configuration through the CLI; this run built its plan in code). Neutral caps (ACE/CT3) built by CHARMM-GUI. A fragment ending on HSE. Any GPU platform. CI runs none of the real-job tests (fixture untracked).
- **Where the evidence is.** Run directory and logs in the session scratch directory, outside version control.
- **Related:** DD-360, DN-033, DD-299, DD-303, DD-316, EV-BENCH-255.

## EV-BENCH-264: DD-362 live: ChEMBL ids survive `run` and join their labels in `export-dataset`, on a 100-compound AChE screen (after DD-369)

- **Date:** 2026-10-14. **Kind:** one live ChEMBL retrieval, one stopped and one completed real Vina `run`, one `export-dataset`, and an independent checker that never imports dock2md. **Source tree:** branch `worktree-plip-interaction-coordinates` (PR #388) at `63037d3` for retrieval and docking, then at the merge of DD-369 (`5ab7e22`) for the export; `PYTHONPATH` set to the worktree's `src`, env `dock2md`, `PYTHONNOUSERSITE=1`. Vina 1.2.5, Meeko 0.7.1.
- **Inputs.** `chembl retrieve` from a copy of the shipped `chembl.yaml` (values only): CHEMBL220, IC50/Ki, relation `=`, pChEMBL ≥ 8.5, assay type B with confidence 9, quality filters on, inactives at ≥ 10 µM with `discordant: exclude_from_both`. ChEMBL_37, retrieved 2026-10-14T11:47:33Z. 205 actives and 1,420 inactives with an SDF; 70 and 177 salts refused (DD-045 default); 6 discordant molecules excluded. Receptor `validation/systems/VAL-010_4EY7_E20/inputs/complex_generic.pdb`, box by `autobox_receptor` on `A:E20:604` (USAGE "Workflow A"), padding 4 Å (21.3 × 13.3 × 18.4 Å), from a copy of `workflow_standard.yaml` with `workers: 8`.
- **Size.** The full 1,625-ligand run was stopped by SIGTERM after about 22 min on the owner's call: about 14 h at the observed rate, for no extra evidence. It had finished 42 compounds and written nothing (all output files 0 bytes, see "Defects" below). The run of record docks the first 50 records of each SDF, copied byte-for-byte by a 20-line splitter (record text unchanged, file order kept). The activity files passed to `export-dataset` are the full, unedited metadata CSVs.
- **Result, docking.** 100 compounds, 4 h 38 min (12:20:31Z to 16:58:43Z), exit 0; 99 `ok`, 1 `failed`. The failure is a manual intervention: CHEMBL3099500 (31 torsions, flagged `flexible_ligand`) had run 1 h 37 min on one core, and its Vina process was sent SIGTERM, which is what `docking.timeout` (off by default) would have done; `run` recorded it at stage `docking_execution` and continued. 20 of 99 carry Vina reliability flags (`flexible_ligand` 17, `ligand_exceeds_box` 8), recorded, nothing refused. `interactions.csv` and `interactions.coordinates.csv` have 1,233 rows each.
- **Result, export.** On `63037d3` `export-dataset` exited 1 on this dataset (`Malformed pose value '' for identifier 'CHEMBL3099500'`), as did `dock2md fingerprint`: DD-369, fixed on `fix/fingerprint-blank-pose-rows` (#392) and merged into this branch. After the merge: 100 compound rows, 99 matrix rows, 52 feature columns, 100 identifiers labelled, 1,233 pharmacophore points.
- **Result, independent check** (`check_export.py`, reads only the files). Every SDF title of the 100 docked records is a `compounds.csv` identifier and there are no others; all 50 from the actives file are labelled `active` and all 50 from the inactives file `inactive`; `pchembl_median`/`min`/`max`/`n_pchembl_values` recomputed from the raw ChEMBL rows match for the 84 compounds with any pChEMBL value (the other 16 have none, which matches inactives known only as `>` bounds); status and docking score equal the run's summary for all 100; the matrix holds exactly the 99 `in_feature_matrix = 1` compounds; one pharmacophore point per interaction row.
- **Defects found** (in REL-QUAL-0142946 `FINDINGS.md`, not fixed here). F-R1: with `workers > 1` every pool task docks a whole DD-126 preparation chunk of 32 compounds before returning, so nothing reaches `interactions.csv`, the resume checkpoint or the `Progress:` line until a worker has docked 32 compounds, and an interrupted run loses that work. F-R2: SIGTERM to `dock2md run` orphans its workers and their Vina processes. F-R3: `--cpu` is fixed at `cpu_count // workers` while F-R1 leaves workers idle, so most of the run used 1 to 4 of 8 cores. All three are in frozen execution code.
- **Not shown.** Whether a model trained on this bundle beats a ligand-only baseline. Atom-resolved feature keys. MD occupancy. Any target but AChE, any engine but Vina, any run larger than 100 compounds to completion. The pChEMBL median remains an owner decision (DD-362).
- **Where the evidence is.** `/mnt/d/Research_works/Dock2MD/Claude/experiments/dd362_live_export_2026-10-14/` (D: drive, outside version control): configs, `PROVENANCE.md`, `chembl/`, `ligands_subset/`, `run_subset.log`, `output_subset/`, `export/`, `check_export.py`, `sdf_head.py`. `output/` and `run.log` are the stopped full run, not a result.
- **Related:** DD-361, DD-362, DD-369, DD-126, DD-058C, DD-161, DD-288.

## EV-BENCH-266: Which pre-DD-375 results carry wrong-face ligand hydrogens: a read-only stereo check of stored corpus complexes

- **Date:** 2026-10-16. **Kind:** read-only check; nothing was rebuilt or edited. **Tool:** `REL-QUAL-0142946/checks/pdb_ligand_stereo.py` (RDKit only, never imports dock2md): derive stereo from the 3D coordinates of the ligand residue and compare its InChI with the reference SDF's.
- **Result.** `experiments/VAL-006_1HXW/prepared_complex.pdb` (RIT, crystal pose through `md run`): stereo matches the reference. `experiments/VAL-006_1HXW/val006_redocking/complex_all_poses.pdb` (stored 2026-07-30 output of the redocking validator, which rebuilds each docked pose with `CoordinateTransfer`): the native `REF` matches; docked poses P02, P03, P04, P07 and P09 match, P01, P05, P06 and P08 do not. VAL-010 and VAL-012 hold only hydrogen-free crystal complexes (`complex_generic.pdb`), so there is nothing to check there.
- **Reading.** The defect is confined to poses rebuilt through `CoordinateTransfer`, consistent with DD-375. The stored redocking report's numbers are heavy-atom and are not changed by it. Not measured: any effect on PLIP fingerprints or on MD started from a rebuilt docked pose.
- **Related:** DD-375, EV-BENCH-264.


## EV-BENCH-265: DD-370 result: on 399 AChE compounds under a scaffold split, no evidence that docking-interaction features add to ECFP4 (LI − L −0.007, 95% interval −0.026 to +0.013)

- **Date:** 2026-10-14 to 2026-10-16. **Kind:** the pre-specified DD-370 test. That is one seeded compound draw, one real Vina `run` (stopped once and resumed), one `export-dataset` and the committed analysis script. It is **pre-specified, exploratory, and covers one target.** The specification (`c198362`) was committed and pushed before any docking or model run. **Source tree:** branch `exp/dd370-interaction-vs-ligand-baseline` (PR #395). Selection and the first docking invocation (from 17:37:38Z) ran from the worktree just before `f70c1b9` was committed (17:37:49Z), so from an uncommitted tree. That commit's only change is the experiment's output layout, which the runs used; the resume and the export ran at `f70c1b9`. Its `src/` is identical to #388's `3e4fc64`, so no package code differs between the two. `PYTHONPATH` was set to the worktree's `src`, env `dock2md`, `PYTHONNOUSERSITE=1`. Vina 1.2.5, Meeko 0.7.1. Analysis script `benchmark/model_baseline/dd370_baseline.py` at the same commit (sha256 `e76d466b…`), `python -I`, numpy 2.4.6, scikit-learn 1.9.1, RDKit 2026.03.6. The script never imports dock2md.
- **Compound set.** EV-BENCH-264's ChEMBL_37 CHEMBL220 retrieval. All 205 actives with an SDF, and 205 of its 1,420 measured inactives drawn with `random.Random(20261014)` (`selection.csv`). A re-run of the draw was byte-identical. Receptor, box and docking settings are EV-BENCH-264's, plus `docking.timeout: 1800` as DD-370 specifies, `workers: 8`, `--prepare-batch-size 1`.
- **Docking.** 410 compounds docked; 399 `ok`, 11 `failed`. Nine failures were Vina runs that hit the 1,800 s timeout (3 actives, 6 inactives), and 2 actives were refused by Meeko preparation. 105 of the 399 carry Vina reliability flags (`flexible_ligand` 95, `ligand_exceeds_box` 26); they were recorded and nothing was refused. The analysed set is 200 actives and 199 inactives across 271 Murcko scaffolds, with 67 interaction features.
- **Deviations.** (1) The first invocation (from 17:37:38Z on 2026-10-14, about 1 h 50 min) was killed by the host's memory guard, not by `run`. The CI suite was running on the same machine at the time, but the cause was not established. 116 compounds were checkpointed. The owner approved the resume, which ran with `--resume always` and the same command (04:42:31Z to 08:37Z on 2026-10-16, exit 0). (2) As DD-058E designs, the resume re-attempted the first pass's 6 failures. Two of them (CHEMBL243056, CHEMBL243062) then docked and are analysed; the other four failed again. DD-370 does not say whether a failure is retried. Both attempts used identical settings, and no choice was made after any result was seen. (3) Because of DD-378 (#396), the export's `compounds.csv` lists 416 rows, the dataset card says `failed: 17`, and the script's exclusion tally reads 11 active and 6 inactive. The correct count is 11 failed compounds: 5 active and 6 inactive. The export was not regenerated, since it is the input of record and the analysis reads only matrix rows, which are right. (4) Five compounds that finished docking in the first invocation were not saved, and the resume docked them again: CHEMBL4458217, CHEMBL4462369, CHEMBL4466652, CHEMBL4469343 and CHEMBL4471659 (candidate indices 123 and 125 to 128). The first invocation's saved rows are indices 0 to 121 without a gap. Results are written in candidate order, so a compound that finished behind an unfinished one waited unsaved and was lost with the kill (REL-QUAL-0142946 F-R6, frozen execution code). Vina was not seeded, so their analysed poses are the resume's, not the first pass's. (5) Timeouts depend on host load. Both compounds that docked on the resume had hit the 1,800 s timeout in the first invocation, while the CI suite shared the machine. The 9 final timeouts are therefore a property of this host and its load during the run, not of the compounds alone.
- **Validation (DD-370 §"Validation before the result is read").** The scrambled-label control (seed 20261099, one repeat) gave I AUC 0.436 [0.346, 0.527] and L 0.500 [0.435, 0.564]. Both intervals contain 0.5: PASS. Every SMILES parsed. An independent check found the analysed identifiers are exactly the export's 399 in-matrix labelled ones (no conflicts, no duplicates, all from `selection.csv`). The 11 not analysed are exactly the compounds whose last attempt failed. The ceiling rule (L ≥ 0.95) was not reached.
- **Result** (mean of 25 fold AUCs, 5 folds × 5 repeats of StratifiedGroupKFold by scaffold; 95% interval by the corrected repeated-CV t; n_test/n_train 0.25):

  | Arm | AUC | 95% interval |
  |---|---|---|
  | L, ECFP4 | 0.904 | 0.844 – 0.964 |
  | I, interaction matrix | 0.717 | 0.635 – 0.799 |
  | LI, both | 0.898 | 0.833 – 0.963 |
  | D, Vina score | 0.644 | 0.538 – 0.751 |
  | H, heavy-atom count | 0.701 | 0.609 – 0.793 |

  | Contrast | ΔAUC | 95% interval | p |
  |---|---|---|---|
  | **LI − L (primary)** | **−0.007** | **−0.026 – +0.013** | **0.49** |
  | I − L | −0.187 | −0.254 – −0.121 | 6 × 10⁻⁶ |
  | I − D | +0.073 | −0.051 – +0.197 | 0.24 |
  | I − H | +0.016 | −0.061 – +0.093 | 0.67 |
  | L − D | +0.260 | +0.121 – +0.400 | 8 × 10⁻⁴ |

  Per fold, LI was above L in 10 of 25 folds and below in 15. The fold differences range from −0.065 to +0.016.
- **Reading, by DD-370's fixed rules.** Primary (rule 3): **"no evidence that the interaction features add to ECFP4 on this set."** This is absence of evidence, not equivalence, and no margin was specified or is claimed. The next steps of the DD-361/362 arc (MD occupancy, pharmacophore output) are therefore **not justified by this result**. What to test next is the owner's decision. Secondary readings are descriptive. Interactions alone fall well short of the ligand's structure (I − L). I is above chance, but its advantage over heavy-atom count is not shown, so the reading is "I's signal is not shown to exceed what size alone gives" (rule 5). Its advantage over the docking score is not shown either. ECFP4 beats the docking score.
- **Not controlled, as DD-370 states.** Actives and inactives may come largely from different publications and assay campaigns, so any arm, L included, can partly learn the source rather than activity. The scaffold split separates series, not sources. Not tested: other targets, engines or receptor structures; graded features; poses beyond the first; other models; regression on pChEMBL. Nothing here concerns prospective performance.
- **Where the evidence is.** `/mnt/d/Research_works/Dock2MD/Claude/experiments/dd370_baseline_2026-10-14/` (D: drive, outside version control): `selection.csv`, `selection_manifest.json` and `ligands/`; `workflow.yaml`; `run.started`, `run.log` (first invocation), `run_resume.started` and `run_resume.log`; `output/`; `export/` and `export.log`; `analysis/dd370_result.json` (with input checksums: `compounds.csv` `2cf2ac57…`, `features_binary.csv` `17ff12c6…`) and `analysis/dd370_folds.csv`; `analysis.log` and `analysis.script_sha`.
- **Related:** DD-370, DD-361, DD-362, DD-369, DD-378, DD-058E, `EV-BENCH-264`.

## EV-BENCH-267: DD-384/385 live: three docked AChE actives through 1 ns GROMACS MD each into `export-dataset --md-runs --pharmacophore`; the join and the Pharmit query are written as specified, and docked donepezil, 8.8 Å from its crystal pose, keeps steady contacts that are not the crystal's

- **Date:** 2026-10-16 to 2026-10-17. **Kind:** one real Vina `run` of 3 compounds, three real 1 ns GROMACS MD runs, one `export-dataset`, and two checks outside the package: a comparison with VAL-010's five Protocol v1 crystal-pose replicas and an in-place pose RMSD. **Source trees:** docking from the `feat/export-md-occupancy` worktree at `b794edf` (main at the time; the DD-384/385 work was uncommitted and touches neither docking nor MD); MD from the private Colab mirror `Dock2MD-colab` at `49431fc`, whose tree outside `colab/` is Dock2MD main `fd7cab8` (between `b794edf` and `fd7cab8` the only `src/` changes are in `chemistry.py`, `cli/docking.py`, `cli/doctor.py`, `md_batch_*`, `publication_provenance.py`, `receptor_ligand_extraction.py` and `validate_config.py`; no protocol, template, topology or engine file); export from PR #400 at `744a1dd`, `PYTHONPATH` set to the worktree's `src`, env `dock2md`, `PYTHONNOUSERSITE=1`. Every `dock2md_version` these runs wrote is wrong (0.2.0 locally where the tree says 0.3.0): DD-399.
- **Inputs.** CHEMBL502 (donepezil, the 4EY7 ligand) and two actives from the DD-370 run (EV-BENCH-265), picked by `pick_md_compounds.py`: status `ok`, torsdof ≤ 6, Murcko scaffold distinct from donepezil's and from each other's, best Vina score first. Receptor: the 4EY7 protein `TER`-split at its chain gaps (gap_route_check_2026-10-03 variant A), box by `autobox_receptor` on `A:E20:604`. Two earlier receptors were dropped, each for a recorded reason: the gap-bridged one was refused at MD preparation (DD-154, correct), and a PDBFixer loop-modelled one failed Meeko receptor preparation (DN-037). Vina 1.2.5: CHEMBL4210316 −13.88, CHEMBL1179697 −13.19, CHEMBL502 −12.22 kcal/mol.
- **MD.** The shipped `md_standard` template (Protocol v1), with these values changed by script and no key added or removed: complex, reference SDF and identifier per compound, `production_length_ns` 1.0 (as the DD-151 4EY7 runs), workspace, `nt`. GAFF2 with amber14sb; GROMACS 2026.3 (conda-forge CUDA build) on a Colab Tesla T4 with `nt` 2: production at 52.4 to 53.5 ns/day, about 35 min per compound, 06:54Z to 08:47Z on 2026-10-17, exit 0 for all three. A first attempt on the workstation (`md_ter/`, `nt` 8) was stopped at about 30 % of CHEMBL502's production on the owner's instruction: it ran at about 3 ns/day while sharing the host with CI and another session's slow-tier tests. It feeds nothing (`md_ter/STOPPED_2026-10-17.md`). The workspaces came back without trajectories, checkpoints and run inputs (`.xtc`, `.trr`, `.cpt`, `.tpr`), as sha256-checked bundles. Ligand RMSD to the first frame stayed at or below 2.1 Å (CHEMBL502 mean 1.5, end 2.0; the other two end at 0.9).
- **Result, export.** Exit 0. 3 compound/pose rows, 17 feature columns, 36 pharmacophore points. All three runs: `identity_check` `matches`, 101 frames from 0 to 1000 ps, engine recorded (GAFF2, amber14sb, GROMACS 2026.3), sha256 of the occupancy, retention and reference-frame files. 14 MD-only features fall outside the docking schema and are listed in the manifest. The Pharmit query has 6 consensus features (5 switched on, all supported by 2 of 3 compounds): an aromatic feature at Trp286, an acceptor at Phe295 with its direction, and four hydrophobic features along Tyr341, Trp286, Tyr72, Phe338 and Tyr337, with MD residue occupancies from 0.09 to 0.99.
- **Result, docked against crystal donepezil.** Symmetry-aware heavy-atom RMSD between docked pose 1 and crystal E20, in place (both in the 4EY7 frame; Trp86 and Trp286 Cα coordinates identical in the two files): **8.82 Å**. The crystal places the piperidine N 6.9 Å from Trp86 Cα; the docked pose puts it mid-gorge (10.1 Å from Trp86, 11.1 Å from Trp286). Over 1 ns, the docked-pose MD and the five crystal-pose replicas share four of their six ≥ 50 % contacts: Trp86 hydrophobic 0.90 (crystal mean 0.95, range 0.88–1.00), Trp286 hydrophobic 0.98 (0.86, 0.73–0.93), Tyr341 hydrophobic 0.93 (0.94, 0.89–0.99) and the Tyr337 hydrogen bond 0.75 (0.85, 0.35–1.00). The crystal pose's Phe295 hydrogen bond (0.95, never below 0.74) is absent from the docked-pose run (0.00); in its place are a Tyr124 hydrogen bond (1.00) and Tyr72 hydrophobic (0.93), which the crystal runs never form (≤ 0.02). The docked pose did not move toward the crystal pose in 1 ns; it held its own contacts.
- **What this shows.** The DD-384 join and the DD-385 query run end to end on real docked poses and real trajectories through the package, with no hand step between `run`, `md run` and `export-dataset`. It also shows the limit the card must state: a high MD occupancy says a pose kept its contacts, not that the pose is right. The card's MD paragraph now says so (#400, test in `test_dd384_md_occupancy_join.py`). Here the misplaced donepezil pose did not stop the query having a Phe295 acceptor, but only because the other two compounds supply it.
- **Not shown.** That the query loads in Pharmit or retrieves actives (no screening). Convergence: one 1 ns replica per compound. Atom-level contacts: occupancy is keyed by residue and type. Any target but AChE, any engine but Vina and GROMACS. That the Colab T4 and a workstation give the same occupancies; the local run was stopped, so they were not compared.
- **Defects found.** DD-399: `dock2md_version` (in `run_manifest.json`, `PROVENANCE.md`, `CITATION.txt` and the dataset card) comes from the installed distribution's metadata, not from the source tree that ran. With the editable install pointing at the canonical checkout (0.2.0), every artifact written from a `PYTHONPATH` worktree (0.3.0) recorded 0.2.0. The git commit in `PROVENANCE.md` is right.
- **Where the evidence is.** `/mnt/d/Research_works/Dock2MD/Claude/experiments/md_pharmacophore_live_2026-10-16/` (D: drive, outside version control): `pick_md_compounds.py`, `workflow_ter.yaml`, `docking_ter/`, `make_md_configs.py`, `md_colab/` (configs, logs, `source_sha.txt`, the three workspaces), `colab_bundles/` (sha256-checked), `runs.csv`, `run_export.sh`, `export_source_sha.txt`, `export_md/`, `compare_docked_vs_crystal.py` and `.csv`, `docked_vs_crystal_rmsd.py`, `donepezil_orientation.py`. Inputs travelled to Colab on the mirror branch `live-md-2026-10-17` (`8b86ee3`, sha256 `1334f155…`). `md/`, `md_modelled/`, `docking/`, `docking_modelled/` and `md_ter/` are the dropped attempts.
- **Related:** DD-384, DD-385, DD-399, DD-370, DD-154, DN-037, DD-151, EV-BENCH-264, EV-BENCH-265.

## EV-BENCH-268: DD-409 stopped at its own validation 1: a query built from a real active's docked pose retrieves the docked pose but none of its 50 ETKDGv3 conformers; the enrichment test was NOT run and nothing about enrichment was computed

- **Date:** 2026-10-21. **Kind:** the first validation step that DD-409 prescribes before any enrichment is computed, one real Pharmit search, and a diagnostic run afterwards that feeds no arm, threshold or result. **Label: STOPPED AS SPECIFIED; the test is not run.**
- **Data checks (passed first).** `compounds.csv` sha256 `2cf2ac57…` and `features_binary.csv` `17ff12c6…` match DD-409; 399 compounds (200 active, 199 inactive), 271 scaffolds, 67 interaction features.
- **Validation 1.** Target `CHEMBL1081032` (the first training active of repeat 0, fold 0 with pose-1 points). A query of 5 enabled features at `--pharmacophore-min-support 1.0`, built from that compound's own pose-1 points, searched against its 50 ETKDGv3 conformers and those of 50 other compounds (RDKit 2025.09.5, Pharmit built locally at `49d2c0a`, analysis script at `44c9e8b`, PR #428). Result: not retrieved, no other hits. Per DD-409 the work stops and no result is read. No parameter was changed and no second compound was tried.
- **Diagnostic (after the stop; not part of the test).** Re-docking with the DD-370 settings reproduces the pose (first acceptor point 0.15 Å from the original run's). The query points lie on the pose's own features (aromatic points 0.05 Å from the ring centres). A correctly built pose with hydrogens, placed in the same database, **is** retrieved by the full 5-feature query; **0 of the 50 conformers are**. Three-feature subsets are matched by 9 to 98 of 100 records (2 aromatic + 1 acceptor: 37 of 50 conformers; 2 acceptors + 1 donor: 1 of 50). Two artefacts of the diagnostic itself were found and removed (aromaticity lost through PDBQT; a pose without hydrogens, on which Pharmit perceives no aromatic feature).
- **What this shows.** Pharmit reads the DD-385 query, the points are in the right frame, and the docked pose satisfies its own query. The failure is conformer coverage: no unconstrained ETKDGv3 conformer places all five features within their radii (0.5 Å for H-bond points) after superposition. The control as written cannot pass for a flexible compound. The same limit would apply to the real scoring, whose hit rate could be very low, and DD-409's degenerate-query reading (median enabled features) does not cover a low hit rate with enough features.
- **Not shown.** Whether the query ranks held-out actives above inactives beyond ligand size (DD-409's question): no enrichment, scrambled control or 25-fold run was computed. Nothing about any second target.
- **Decision (2026-10-21, owner delegated it).** Accept the stop: the test is reported as not run, with this diagnostic as the reason. The `DATASET_CARD.md` wording stays "a hypothesis from docked poses, not validated by screening". DD-409 is not edited (its text forbids it); PR #428 (analysis script) is closed unmerged and its branch kept.
- **If it is ever resumed, settle first, in an addendum written before any run:** (a) the control, for example the training active's docked pose added to the control's database next to its conformers (it tests that Pharmit reads the query and passes, but does not make the scoring more sensitive); (b) a hit-rate floor reading, such as a mean hit rate below a stated X meaning "unanswered"; (c) the H arm. DD-409's rationale cites DD-370's heavy-atom result (AUC 0.701), which is a RandomForest fitted per fold on the count (`benchmark/model_baseline/dd370_baseline.py`), so the direction was learned; #428 ranks by the raw count with a fixed direction, which is a different baseline. Changing the scoring conformers changes the question P answers (DD-409 excludes the test compound's docked pose on purpose).
- **Where the evidence is.** `/mnt/d/Research_works/Dock2MD/Claude/experiments/dd409_enrichment_2026-10-21/` (D: drive, outside version control): `SELF_RETRIEVAL_RESULT.md`, `SELF_RETRIEVAL_DIAGNOSTIC.md`, `diagnostic_scripts/`, `selfretrieve/`. The docked poses of the DD-370 run were not kept as files; the diagnostic pose was re-docked.
- **Related:** DD-409, DD-385, DD-370, EV-BENCH-265, EV-BENCH-267.


## EV-BENCH-269: DD-409 as amended by DD-415, 25 splits: the shipped defaults give a searchable query (at least 3 switched-on features) in 8 of 25 splits; the reading is "degenerate", the question is unanswered, and the scrambled control did not test for a leak

- **Date:** 2026-10-21. **Kind:** one run of `benchmark/pharmacophore_enrichment/dd409_enrichment.py` on the DD-370 export, as specified by DD-409 and amended by DD-415. **Label: PRE-SPECIFIED, EXPLORATORY, ONE TARGET, AMENDED AFTER A FAILED CONTROL** (DD-415 says so). Result files on the D: side: `experiments/dd409_enrichment_2026-10-21/result/dd409_result.json` and `dd409_folds.csv`. Script sha256 `2b7d3a7bccd7d0f385888d11bf445e1cd03e58056f07c2d6a4ad90a3cef1c441` (commit `8d3f1d5`, pushed before the run; DD-415 pushed at `866546f` before any search); RDKit 2025.09.5, scikit-learn 1.9.1, numpy 2.4.6, Python 3.12.14, Pharmit `49d2c0a` built locally, binary sha256 `0ef648c9…bc8113`; `dock2md` measured from the worktree's own `src`.
- **Order of events, as it happened.** (1) The first control failed (`EV-BENCH-268`). (2) Before any search, H and D were checked against DD-370 using labels only: raw heavy-atom count 0.7281, fitted RandomForest 0.7006; raw negated Vina 0.7459, fitted 0.6440. (3) DD-415 was written and pushed. (4) The amended control was run once and failed because of a defect in the script's own pose loader: the Open Babel SDF fills the molfile valence column, RDKit then reads no implicit hydrogens, and the pose was searched as 35 atoms without hydrogens instead of 70. The cause was confirmed on the real pose, a regression test that fails without the fix was added, the fix was pushed (`8d3f1d5`), and no DD-415 parameter changed. (5) The amended control was rerun and passed: the docked pose was retrieved, none of the 50 conformers and none of the 50 other compounds were. (6) `analyse` was run once.
- **Result, read as DD-409 fixes it: degenerate.** 17 of the 25 splits were unsearchable (a query with fewer than three switched-on features, which Pharmit refuses to search); none was refused. Switched-on features per split: 2 in 17, 3 in 7, 4 in 1; median 2, below the pre-fixed 3. DD-409: "the shipped defaults do not give a usable query on this population; the AUCs are reported and the question is unanswered, not answered no." The hit-rate floor of DD-415 (0.10) did not apply: mean hit rate over all 25 splits was 0.20.
- **All four arms, mean ROC-AUC over the 25 splits (corrected repeated-CV interval, p against 0.5).** P 0.5512 [0.4529, 0.6494] (p 0.29); H 0.7281 [0.6312, 0.8249]; D 0.7459 [0.6218, 0.8700]; S 0.8544 [0.7758, 0.9330]. Contrasts: P − H −0.1769 [−0.3066, −0.0471] (p 0.0096); P − D −0.1947 [−0.3642, −0.0252]; P − S −0.3032 [−0.4137, −0.1927]. **These contrasts are not read.** In 17 of the 25 splits P is 0.5 by construction (no query was searched), so the P mean describes the unsearchable splits, not the query's ranking. Hit rate: 0 in the 17 unsearchable splits, 0.45 to 0.73 in the 8 searched ones. The per-split table is in `dd409_folds.csv`.
- **Post hoc, descriptive, not a result.** In the 8 searchable splits only: mean P 0.660, H 0.718, D 0.702, S 0.863; P was above H in 2 of the 8. The subset was chosen after the result was seen, the splits share training data, and DD-409 says what such a number may be used for: nothing. It is written here because a reader can compute it from the table.
- **The scrambled control passed vacuously.** All five control splits (one repeat) scored P exactly 0.5 (the interval collapsed onto 0.5 and the p value is `NaN`), one of them recorded as refused. A searched query does not give exactly 0.5 five times, so the others can only have been unsearchable; the control's per-split table was not saved, so this is inferred from the summary, not read from rows. "Contains 0.5" therefore held by construction. The control therefore did not test the pipeline for a leak. What rules a leak out here is structural, not this control: the query is built from training-fold actives only, and the script's test asserts that no test-fold compound is in the query population. The script printed "PASS" and did not say the control was uninformative; that is a defect of the script's reporting, not changed after the run.
- **What this shows.** With DD-385's shipped defaults (support 0.5, at most five switched on) and 160 diverse training actives per split, the consensus query has two features in most splits, which Pharmit cannot search, and in the rest three or four. On this population the capability as shipped does not usually produce a searchable query. The package writes such a query without a warning (filed as DD-417).
- **Not shown.** Whether the query ranks held-out actives above inactives: in the 8 searchable splits, 8 non-independent splits chosen after the fact cannot say. Whether a lower support threshold, a different radius or a per-split choice of settings would give searchable queries, and with what ranking: not tested, because DD-409 forbids changing settings after seeing the result; that would be a new specification. Any other target; the source confound of DD-409 stands.
- **Where the evidence is.** `/mnt/d/Research_works/Dock2MD/Claude/experiments/dd409_enrichment_2026-10-21/` (D: drive, outside version control): `result/`, `control_pose/` (sha256 `23f90830…d39c`), `check_h_arm.py`, `SELF_RETRIEVAL_RESULT.md`, `SELF_RETRIEVAL_DIAGNOSTIC.md`. The amended control's printed output is in this entry's "order of events" (pose retrieved, 0 of 50 conformers, 0 other compounds).
- **Related:** DD-409, DD-415, DD-385, DD-417, DD-370, `EV-BENCH-265`, `EV-BENCH-268`.

## EV-BENCH-270: Dock2MD's pharmacophore query against Pharmit's own query from the same docked pose, on four AChE compounds: both fail the same way on the flexible ones (conformer coverage), and on a rigid one Dock2MD's hydrophobic features make the query miss its own pose

- **Date and kind.**
  - Date: 2026-10-21.
  - Two rounds of a diagnostic A/B, both outside the DD-409 test. Nothing here feeds DD-409's arms, thresholds or result.
  - Label: **DIAGNOSTIC, ONE TARGET, FOUR COMPOUNDS, NOT A BENCHMARK.** Nothing about screening or enrichment is measured.
- **Arms.**
  - **A** is DD-385's single-compound query (`build_pharmacophore`, `min_support=1.0`, `max_enabled=5`) built from the stored DD-370 pose-1 points, measured on `origin/main` `d553bc2`.
  - **B** is Pharmit's own structure-derived query. It was obtained from a local `pharmit server` (`49d2c0a`, binary sha256 `0ef648c9…bc8113`) by replaying the web client's calls: `setreceptor`, then `getpharma` with the hydrogenated docked pose and `reckey`.
  - Both arms were searched with the same Pharmit `dbsearch`.
  - Database: the compound's 50 ETKDGv3 conformers (RDKit 2025.09.5, seed 20261019, the DD-409 settings; the `dock2md-ci` env reproduces the stored DD-409 conformers to 5e-5 Å), plus its docked pose, plus the same 49–50 other compounds as DD-409's control.
- **Round 1, CHEMBL1081032 (the EV-BENCH-268 compound, 6 rotatable bonds).**
  - Arm A rebuilt from `origin/main` is byte-identical to EV-BENCH-268's stored query.
  - Both arms retrieve the pose and **0/50** conformers, with or without receptor excluded volume (tolerance 1.0).
  - A superposition check that does not use Pharmit agrees: no conformer places all of either arm's sites within radius. The nearest conformer is 1.51 Å heavy-atom RMSD from the pose.
  - The arms' shared features sit on the same atoms, within 0.05–0.25 Å of each other.
  - B uses 1.0 Å radii everywhere. B leaves switched off the phenyl aromatic that A switches on: Pharmit perceives no aromatic ring on TRP86, with or without receptor hydrogens. B switches on three hydrophobics and the carbamate ether oxygen.
  - Radius swaps did not rescue either arm: A at 1.0 Å retrieves 1/50; B at A's radii, 0/50.
- **Round 2, plan fixed before selection.**
  - Plan: `PLAN_round2.md`, sha256 `f834c134…`. Compounds were taken from repeat 0, fold 0 training actives at ranks 0, n/2 and n−1 by rotatable bonds.
  - Each pick was re-docked with DD-370's workflow plus `docking.seed` 20261021. A repeat run gave byte-identical interaction files.
  - A pick qualified only if every switched-on A centre had a same-type re-dock point within 0.5 Å.
  - **Median, CHEMBL3585779 (8 rotatable bonds): both arms retrieve the pose and 0/50 conformers.** The geometric check gives 0/50 for both.
  - **Low, CHEMBL2007996 (0 rotatable bonds, the first replacement):** A does **not** retrieve its own pose and retrieves 0/50 conformers. B retrieves the pose and 50/50. Geometrically, all 50 conformers fit both arms. Dropping either of two A hydrophobics restores the pose.
  - **High (24 rotatable bonds):** CHEMBL540178, then CHEMBL243062 and CHEMBL243056, all failed reproduction: centres 3.3, 3.3 and 11 Å from any re-dock point, all flagged `flexible_ligand;ligand_exceeds_box`. Per the plan the stratum has no compound.
  - **Labelled extra, CHEMBL140476.** It failed the centre check only because a clustered centre is a mean of two points; point-level reproduction is 0.03–0.07 Å. This was recorded in `PLAN_round2_ADDENDUM_1.md` before any search. Results: A retrieves the pose only at alignment RMSD 0.66 Å and 22/50 conformers; B, 50/50.
- **The hydrophobic representation (`DD-420`).**
  - Aromatic and H-bond features of A sit 0.05–0.25 Å from Pharmit's perception on the pose in all four compounds.
  - Every switched-on A hydrophobic sits 1.13–1.47 Å from any Pharmit-perceived hydrophobic, outside its 1.0 Å radius. PLIP's ligand point is one carbon atom; Pharmit's hydrophobic feature is a group centroid.
- **Vectors.**
  - With `vector_on: 1`, the source pose is lost whenever an H-bond vector is about 60° or more from the atom's own direction (measured 48° kept; 68–172° lost). Pharmit's index uses a 60° cone, and both arms set the vector toward the receptor partner.
  - This is Pharmit's design, not a Dock2MD deviation. DD-385 writes `vector_on: 0`. A point *without* the key reads as vector on (`pharmarec.cpp:399`).
- **Excluded volume and other compounds.**
  - Receptor excluded volume changed no conformer count in any compound; it only removed other compounds.
  - Full queries retrieved 0 other compounds for the failing compounds. For the rigid pair: A 0 and 3, B 11 and 9.
- **What this shows.**
  - The EV-BENCH-268 failure is not specific to Dock2MD's feature construction: Pharmit's own query fails the same way on the two flexible compounds.
  - Separately, DD-385's hydrophobic placement makes a rigid compound's query miss its own pose.
- **Not shown.**
  - Consensus queries (min-support 0.5), screening, other targets.
  - Two of the four compounds are stereo variants of one scaffold.
  - Re-docked poses stand in for DD-370's unkept ones; the reproduction check bounds the difference.
- **Where the evidence is.** `/mnt/d/Research_works/Dock2MD/Claude/experiments/pharm_ab_validation_2026-10-21/` (D: drive, outside version control):
  - `REPORT.md` (round 1) and `REPORT_round2.md`;
  - the plan and addendum;
  - `round2/` (per-compound queries, results, poses, run logs);
  - `run/vec_check.json`;
  - `scripts/`.
- **Related:** DD-420, DD-385, DD-361, DD-409, DD-415, DD-417, EV-BENCH-268, EV-BENCH-269.


## EV-BENCH-271: DD-420 regression check on 99 AChE compounds: only an oracle snap-and-merge of hydrophobic points restores own-pose retrieval; a second class mismatch (aromatic points on non-aromatic rings, DD-422) explains most remaining misses

- **Date and kind.**
  - Date: 2026-10-21 to 2026-10-22.
  - Label: **PRE-SPECIFIED DIAGNOSTIC, ONE TARGET, NOT A BENCHMARK.** The plan and reading rule were written before any docking or search, but in a local file only, so this is pre-specified, not pre-registered. Nothing about screening or enrichment is measured.
- **Population.**
  - 120 identifiers drawn (Python `random.Random(20261021).sample`) from DD-370's `selection.csv`.
  - Re-docked with DD-370's workflow settings plus `docking.seed: 20261021` and `keep_raw_docking_output`, 8 workers, on source byte-identical to `origin/main` `be2accc` (branch HEAD `1ea5529`, docs/tests-only diff).
  - The first attempt died with the session's sandbox at 85 of 120: `/tmp` became read-only, then a bus error. It was resumed with `resume=auto`, and the checkpoint was accepted against the run's provenance. Both logs are kept.
  - Run outcome: 115 ok, 5 refused. Two refusals are reconstruction `CoordinateTransferError`; three are Vina timeouts at 1800 s. A resumed retry of a failed compound added a second `failed` row; `export-dataset` collapsed these and wrote one row per compound.
  - 16 more compounds were excluded by the analysis's own pose loading (Open Babel PDBQT to SDF, then the DD-409 template bond-order step): 11 valence errors on nitrogen, 4 template mismatches, 1 kekulization. This loading is analysis tooling, not package code. The exclusions lean toward compounds with charged nitrogens, so the 99 are not a random 99.
- **Method.**
  - The package's own `build_pharmacophore` (`min_support=1.0`, `max_enabled=5`) and `pharmit_query` built each compound's single-compound query from `export-dataset --pharmacophore` points.
  - The query was searched with local Pharmit `49d2c0a` `dbsearch` over a database of the 99 hydrogenated poses.
  - Pharmit's `--cmd pharma` perception on each pose supplied the oracle arms and the distances.
- **Arms** (DD-420's options).
  - A0 shipped.
  - A1 snap to nearest perceived hydrophobic (oracle).
  - A1b snap plus merge of points landing on one centroid. Oracle; added after the named control, before any population search, labelled post hoc.
  - A2 hydrophobics off.
  - A3 radius 1.5 Å; A4 radius 2.0 Å.
- **Results.** Own-pose retrieval (E1) is a fraction of searchable queries; E0 is the fraction searchable (≥ 3 points on).
  - On the 78 queries where A0 switched on a hydrophobic:
    - A0: E1 0.167.
    - A1: 0.462.
    - **A1b: 0.816 (62/76), E0 0.974.**
    - A2: 0.623 of searchable, but E0 0.679.
    - A3: 0.410.
    - A4: 0.449.
  - On the 21 queries without a hydrophobic switched on, every arm gives 0.619.
  - Other compounds returned per query, median and mean, on the hydrophobic subset:
    - A0: 0 and 1.15.
    - A1b: 1 and 9.11.
    - A3: 0.5 and 2.74.
    - A4: 2 and 4.83.
- **Reading rule outcome.**
  - Only A1b meets "fixes" (E1 within 5 points of 0.619 and E0 down by ≤ 5 points).
  - A1b fails "acceptable" by the letter: the median of other compounds returned may be at most twice A0's, A0's is 0, and A1b's is 1.
  - No arm was chosen; the owner chooses.
- **Named control CHEMBL2007996** (round-2 data of EV-BENCH-270).
  - A0 and A1 miss the pose: two of three hydrophobic carbons snap to one Pharmit centroid, and Pharmit matches query points to distinct features.
  - A2 is unsearchable (2 points).
  - A1b, A3 and A4 retrieve the pose and 50/50 conformers.
- **Geometry (E3, all switched-on A0 features).** Distance to the nearest same-class perceived feature:
  - Hydrophobic: median 1.40 Å, 20% within 1.0 Å (n 567).
  - Aromatic: 89% within 1.0 Å (n 159).
  - Acceptor: 98% within 1.0 Å.
  - Donor: 100% within 1.0 Å.
  - PositiveIon: 16 of 17 have no perceived positive ion on the pose. Not examined further; each pose's charge state comes from the template SMILES that `export-dataset` took from the ligand SDF (no activity file was given).
- **Post-hoc miss attribution** (not a plan endpoint; `scripts/miss_attribution.py`). A miss is attributed to every switched-on point with no same-class perceived feature within its radius.
  - A0's 73 misses: 63 involve a hydrophobic, 18 involve an aromatic point on a non-aromatic ring (10 both), 2 an acceptor, 2 a positive ion with a hydrophobic.
  - A1b's 22 misses: 17 are the non-aromatic-ring aromatic alone; 2 acceptor, 2 positive ion, 1 with every point within radius.
  - A3's 54 misses include 18 with every point within radius: the one-to-one effect of the control.
- **Second finding (DD-422).**
  - **Correction (2026-10-22, DD-425, `EV-BENCH-272`).** In 6 of the 18 below, all tacrine-type (CHEMBL338755, CHEMBL4208641, CHEMBL4294640, CHEMBL445454, CHEMBL4533477, CHEMBL4789145), the analysis loader put the aromatic bonds on the saturated ring. PLIP's point was on the aromatic benzo ring, so these are loader artefacts, and the finding holds for 12. The "21 queries without a hydrophobic: every arm gives 0.619" result and the miss attribution used the same loader. With Dock2MD's own reconstruction, the shipped code retrieves 27/30 there. The text below is left as measured.
  - 18 of the 159 aromatic features (18 compounds, all switched on) sit 0.00 Å from the centroid of a ring RDKit does not perceive as aromatic on the same pose, and 2.1–2.5 Å from any Pharmit aromatic.
  - The rings: tacrine's saturated ring (7), isatin dicarbonyl rings (3), oxindole-type lactams (3), and one each of lactone, methylenedioxy, barbiturate, dihydropyridine and 2H-chromene.
  - Cause: PLIP's `find_rings` accepts planar rings as aromatic; Pharmit's Aromatic SMARTS require aromatic atoms.
- **Not shown.**
  - Consensus queries, screening, other targets.
  - Whether a non-oracle reimplementation of Pharmit's grouping reaches A1b.
  - The combined effect of fixing DD-420 and DD-422. The attribution suggests most remaining misses would go, but that was not measured.
- **Where the evidence is.** `/mnt/d/Research_works/Dock2MD/Claude/experiments/dd420_regression_2026-10-21/` (D: drive, outside version control):
  - `PLAN.md` (sha256 `f077e68a…d25e`), `PLAN_ADDENDUM_1.md` (`90e25702…2eaf`), `PLAN_ADDENDUM_2.md` (`1c1d8785…cdf914`);
  - `scripts/` (`analyse.py` `1ab1f7a2…7bca`, the post-hoc diagnostics);
  - `run.log`, `run_resume.log`, `output/`, `export/`;
  - `analysis/result.json` (`dc714c0c…e777`), `analysis/searches.csv` (`ff202cb0…d953`), per-compound queries, poses and perception.
- **Related:** DD-420, DD-422, DD-385, DD-361, DD-133, EV-BENCH-270, EV-BENCH-269, EV-BENCH-268.

## EV-BENCH-272: DD-424's Pharmit-compatible points fail the frozen acceptance criteria on the first draw: own-pose retrieval rises from 0.17 to 0.87, but specificity fails G6 and the default export refuses; not shipped

- **Date and kind.**
  - Date: 2026-10-22.
  - Label: **PRE-SPECIFIED ACCEPTANCE TEST, ONE TARGET, NOT A BENCHMARK.**
  - The criteria are `docs/PHARMACOPHORE_FEATURE_FIX_ACCEPTANCE_CRITERIA.md`, merged in #441 before any DD-424 code existed. Its Addendum 3 fixed the scripts by sha256 before any run or search, and Addendum 4 records what happened.
  - Pre-specified in a version-controlled file, not pre-registered.
- **Arms and sources.**
  - R: `origin/main` `b1e1483`. I: DD-424 commit `945c3a0` (PR #443). Each arm ran from a detached worktree at its commit, with 8 workers.
  - The first draw is EV-BENCH-271's 120 identifiers, re-docked with the same workflow and seed. The named control is CHEMBL2007996 through I.
  - The held-out draw of 120 (seed 20261023) was docked by R and I. I's export of it refused, so it was **not searched by I** (see the outcome and the next bullet). *Corrected 2026-10-23: this bullet first said "not exported"; the export ran and exited 1.*
  - Every `run` exited 0. `export-dataset` exited 0 for R and the control, and **1 for both of I's draws**. The held-out draw gave the same refusal over 116 compounds, recorded when that arm finished at 12:37 (UTC−6). Nothing of it was searched.
- **Outcome by criterion** (first draw; E1 is own-pose retrieval over all members of the subset, an unsearchable query counting as not retrieved, as Addendum 1 defines it. *Corrected 2026-10-23: this said "of searchable queries"; the numbers were computed over all members and are unchanged.*).
  - **G0 passes.** R's interaction rows, `ok` summary rows, inclusion and per-compound A0 endpoints equal EV-BENCH-271's.
  - **G1 fails on the letter.** I's default export refused: "No pharmacophore feature is shared by at least 50% of the 115 compound(s)". So I has no `compounds.csv` or feature matrices to compare.
    - Cause: R's two hydrophobic features reach 56% and 51% support. Moving each contact to its Pharmit group's centre spreads those clusters, and I's best feature reaches 45%. Only 15 points were left out as non-aromatic rings.
    - A diagnostic re-export (`--pharmacophore-min-support 0.05`, separate directory) gives `compounds.csv` and feature matrices equal to R's.
  - **G2 passes.** The control retrieves its own pose and 50 of 50 conformers; 21 other compounds are also retrieved.
  - The remaining gates were computed on the diagnostic re-export, with the frozen `evaluate.py` and `gates.py`. The `ev271` loader is gating, the improved loader reported.

| Endpoint | R, `ev271` loader | I, `ev271` loader | R, improved loader | I, improved loader |
|---|---|---|---|---|
| E1, hydrophobic-on subset | 0.167 (13/78) | **0.872** (68/78) | 0.153 (13/85) | 0.894 (76/85) |
| E0, hydrophobic-on subset | 1.00 | 0.974 | 1.00 | 0.976 |
| E1, no-hydrophobic subset | 0.619 (13/21) | 0.714 (15/21) | 0.900 (27/30) | 0.967 (29/30) |
| E1, overall | 0.263 (26/99) | 0.838 (83/99) | 0.348 (40/115) | 0.913 (105/115) |
| Other compounds per query, hydrophobic-on, mean | 1.15 | **7.83** | 1.40 | 8.90 |
| same, median / 90th percentile | 0 / 2 | 1 / 26 | 0 / 2 | 1 / 24 |

  - **G3 passes:** 0.872 ≥ 0.65, E0 0.974 ≥ 0.95.
  - **G4 fails with the `ev271` loader**, on both parts.
    - Six queries have an `Aromatic` point on a ring RDKit calls non-aromatic.
    - E1 on the no-hydrophobic subset is 0.714, against a threshold of 0.85.
    - **G4 passes with the improved loader** (0.967, no violations). All six violations are tacrine-type poses on which the analysis loader moved the aromatic bonds to the saturated ring (DD-425). That ring is 0.33 Å out of plane, the true benzo ring 0.005 Å. DD-424 marked the correct ring.
  - **G5 passes:** 0.838 ≥ 0.80, E0 0.980.
  - **G6 fails:** a mean of 7.83 other compounds per query against a limit of 5.0, and 8.90 with the improved loader. The hydrophobic correction alone (I_H_only) gives 5.68. Among other-compound hits, the fraction sharing the query's Murcko scaffold is 0.025.
  - **G7 not run.**
- **Stop rule.** G1 (letter) and G6 fail on the first draw, so DD-424 is not shipped. The held-out draw was not searched by I: G6 already fails under both loaders, so the held-out result could not change the outcome. Any iteration needs a new addendum and, under Addendum 1, a new held-out draw.
- **What this shows.**
  - Group-centre hydrophobics plus aromatic-ring checks make nearly every single-compound query retrieve its own pose: 0.87–0.89 on the hydrophobic subset, against an oracle ceiling of 0.82 in EV-BENCH-271.
  - The cost is specificity: about 8 other compounds per query instead of about 1. EV-BENCH-271's oracle (9.11) predicted this.
  - The whole-set consensus query at the shipped 50% default no longer finds a supported feature on this set.
- **Second finding (DD-425).** EV-BENCH-271's analysis loader swaps graph-equivalent rings, so 6 of its 18 DD-422 cases are artefacts. Its no-hydrophobic retrieval (0.619) is 0.90 on Dock2MD's own reconstruction.
- **Not shown.** Other targets, screening or enrichment; the held-out draw; any variant of DD-424.
- **Where the evidence is.** `/mnt/d/Research_works/Dock2MD/Claude/experiments/pharm_fix_eval_2026-10-22/` (D: drive, outside version control):
  - `arms.log`, and for each arm `run.log`, `run.exit`, `export.log`, `export.exit` and `source_commit.txt`;
  - `R_d1/evaluation/`;
  - `diagnostic_I_d1_min_support_0.05/`, with `gates_d1_ev271_DIAGNOSTIC.json` (`03d6961e…122d`) and `gates_d1_improved_DIAGNOSTIC.json` (`f7e1f39d…fbe9`);
  - `I_ctl/g2.json` (`f6f49c24…d141`);
  - `scripts/`, with the sha256 values in the criteria's Addenda 3 and 4.
- **Related:** DD-424, DD-425, DD-420, DD-422, DD-415, DD-385, `EV-BENCH-271`, `EV-BENCH-270`.

## EV-BENCH-273: the DD-415 pose loader fixed (DD-425, DD-426): all 115 draw-1 AChE poses load as their compounds (99 before), Pharmit perceives on them exactly what it perceives on Dock2MD's reconstruction, and both arms reproduce EV-BENCH-272's improved-loader results compound by compound

- **Date and kind.** 2026-10-22. A check of benchmark tooling, not a benchmark and not part of DD-424's frozen plan. No package code, no frozen file and no existing evaluation directory was changed.
- **Code.** `benchmark/pharmacophore_enrichment/dd409_enrichment.py` at `05cdb76` (branch `fix/dd425-pose-loader-planarity`), sha256 `c59f2edf…5e65`, the same file that ran. Old loader for comparison: the same script at `68ff81e`. RDKit 2025.09.5 (`dock2md-ci`), Pharmit `49d2c0a`.
- **Inputs.** EV-BENCH-272's draw 1: the 115 compounds with an `ok` pose 1 and pharmacophore points in `R_d1`, their Open Babel pose SDFs (`R_d1/evaluation/d1_ev271/poses/*_pose1_raw.sdf`) and the `canonical_smiles` of `R_d1/export/compounds.csv`.
- **Result, loading.**
  - Old loader: 99 load. Of those, 8 have aromatic bonds on a puckered ring, 0.32 to 0.37 Å out of plane (CHEMBL338755, CHEMBL4208641, CHEMBL4294640, CHEMBL445454, CHEMBL4533477, CHEMBL4583650, CHEMBL4789145, CHEMBL490660). 16 fail: 11 nitrogen valence, 1 kekulization, 4 no template match.
  - Fixed loader: 115 load. The same 8 rings are 0.006 to 0.026 Å out of plane. Every molecule equals its SMILES (graph, bond orders and charges without stereo) and has the full hydrogen count.
  - Cause of the 12 valence and kekulization failures: replaying RDKit's own first match without its internal `SanitizeMol`, then the loader's hydrogen reset, gives the right compound in all 12. The poses carry 1 to 4 polar hydrogen atoms each.
  - Cause of the 4 template mismatches (CHEMBL2178784, CHEMBL3237634, CHEMBL3586196, CHEMBL406645): Meeko `CG0`/`G0` ring cuts. The PDBQT's cut-end `CG0` carbons are `*` with no bonds in the SDF, and the `G0` atoms are absent. The restored cut bond in CHEMBL3237634 is 1.53 Å.
- **Result, perception.** On all 115, Pharmit's `pharma` features on the fixed loader's pose equal those on the improved loader's pose (Dock2MD's own reconstruction, EV-BENCH-272): the same counts per feature type, and every centre within 0.05 Å.
- **Result, retrieval.** The frozen `evaluate.py` (Addendum 3 sha256), `ev271` path, given the fixed script, label `d1_fixedloader`. For R (`R_d1`) and for I's diagnostic re-export (`diagnostic_I_d1_min_support_0.05`), every compound's searchability, switched-on counts, own-pose hit and set of other compounds hit equal the `d1_improved` run's. So the improved-loader column of EV-BENCH-272 is what the fixed benchmark loader gives: R 0.153 (13/85) hydrophobic-on, 0.900 (27/30) without a hydrophobic, 0.348 overall, 1.40 other compounds per query; I 0.894, 0.967, 0.913, 8.90. DD-424's verdict does not change: G6 fails either way.
- **Result, EV-BENCH-268/269.** The DD-409 script loads only the control's pose: CHEMBL1081032, `dd409_enrichment_2026-10-21/control_pose/CHEMBL1081032_pose1_redocked.sdf`. Old and fixed loaders give the same rings there, so those entries are not affected.
- **What this changes in recorded evidence.** EV-BENCH-271's population was 99, not a random 99 of 115, because of DD-426. Its DD-422 count and the no-hydrophobic retrieval of the shipped code were overstated because of DD-425, as already noted there. EV-BENCH-271 and EV-BENCH-272 stay as measured.
- **Not shown.** The held-out draw (it stays unsearched by I). Other targets. Whether a Meeko ring cut can be other than C–C (the fix assumes so and refuses otherwise only when a restored bond does not touch a `*` atom).
- **Review check (2026-10-23, after an external review asked whether ambiguous cases are rejected or settled silently).**
  - *Ring cuts.* Each of the 4 cut compounds has exactly one molecule among the matches that pass DD-426's rule, with restored bonds of 1.50 to 1.56 Å.
  - *Ties.* With the loader at `597709a`, the passing matches give more than one molecule in 22 compounds. In 14, flatness separates them by 0.319 Å or more. In 8 the best are equally flat:
    - a nitro group's oxygens, in 5 compounds;
    - a carboxylic acid's oxygens, in 2;
    - an isopropenyl's end carbons, in 1.
  - *Order dependence.* Taking the other tied match crashes the acid poses (`AtomValenceException`, because the pose's own H is on the other oxygen). For the isopropenyl it puts the C=C on the 1.504 Å bond, silently.
  - *Revised tie rule (DD-425 addendum).* Among equally flat matches, the double bonds go on the shortest pose bonds. If the candidates are within 0.05 Å of each other, RDKit's first match is kept.
  - *Effect.* On both arms' 115 poses the revised loader builds the same molecules as `597709a` atom for atom, and Pharmit's perception equals the reference for all 115. So the results above stand.
  - *New finding: DD-427.* Pharmit perceives every nitro group as a `NegativeIon` on its formally charged oxygen, which is 2.19 Å from the other oxygen in CHEMBL3116291. No query of either arm has a negative-ion point.
  - *Where.* `review_2026-10-23/` under the directory below: scripts, the two loader copies with sha256 values, and one output file per check.
- **Where the evidence is.** `/mnt/d/Research_works/Dock2MD/Claude/experiments/pharm_fix_eval_2026-10-22/`: `scripts/diag_fixed_loader_d1.sh`, `R_d1/evaluation/d1_fixedloader/`, `R_d1/eval_d1_fixedloader.{log,sha256}`, `diagnostic_I_d1_min_support_0.05/evaluation/d1_fixedloader/`, `review_2026-10-23/`. Test fixtures: `tests/fixtures/dd425_pose_loader/`.
- **Related:** DD-425, DD-426, DD-427, DD-415, DD-424, `EV-BENCH-268`, `EV-BENCH-269`, `EV-BENCH-271`, `EV-BENCH-272`.

## EV-BENCH-274: trajectory preparation aborts on every complex with a preserved metal ion, and the DD-437 fix completes it: VAL-011 and VAL-005 failed with `Index[n+3] > n atoms`, VAL-002 (no ion) passed, and after the fix the first two complete and VAL-002's output is bit-identical

- **Date and kind.** 2026-10-26. A defect found by a real run, and its before/after on real archived trajectories. No frozen file, template or protocol value changed.
- **Trees.** Before: `origin/main` `fcc1c06` (worktree `reruns-2026-10`). After: `fix/analysis-trajectory-index-mismatch` on `origin/main` `2b0e8d4` (`trajectory_preparation.py` is unchanged between the two). GROMACS 2026.3, MDAnalysis 2.10.0, dock2md conda env, CPU.
- **Where it was found.** VAL-011 (1OYT, `complex_prepared`, `md_standard`, 1 ns): em, nvt, npt and production all `completed`, exit 0, then `dock2md md run` exited 1 at analysis with `gmx trjconv ... Fatal error: Index[4622] 4625 is larger than the number of atoms in the trajectory file (4624)`.
- **Result, hypothesis test.** The two passes of `prepare_trajectory` replayed with `gmx` on real production trajectories (first 20 ps; `Protein | MOL` as the analysed group):
  - VAL-011 prepared: cluster pass rc 0, second pass **rc 1**, the error above; the group's indices run 1..4626 for 4,624 atoms (not a prefix).
  - VAL-005 replica 05 (single chain, Zn between protein and ligand): second pass **rc 1**, `Index[4067] 4069 > 4068`; indices 1..4069 for 4,068 atoms.
  - VAL-002 (no ion): rc 0; indices 1..2636 for 2,636 atoms (a prefix).
  - Water pass (solute `Protein | MOL`, output solute + water): VAL-005 **rc 1**, `Index[54449] 54451 > 54450`; VAL-002 rc 0.
- **Result, through the package.** `trajectory_preparation.prepare_trajectory` called on the same archived runs (a 20 ps copy), once under each tree:

  | Case | `fcc1c06` | fix |
  |---|---|---|
  | VAL-005 replica 05 | `AnalysisError`, `Index[4067] 4069 > 4068` | succeeded: 4,068 atoms, 35 ligand atoms, 3 frames |
  | VAL-002 | succeeded: 2,636 atoms, 22 ligand atoms, 3 frames | succeeded, same counts |

  VAL-002's `whole.xtc` coordinates, before and after: identical (`np.array_equal`, max difference 0.0, shape 3 x 2636 x 3).
- **Result, end to end.** `dock2md md run --resume --nt 8` on VAL-011's workspace under the fix: exit 0, the completed stages skipped, analysis written (`rmsd`, `rmsf`, `interaction_occupancy`, `ligand_rmsd`, `sasa`, `pca`, `dccm`, `dssp` and the rest).
- **Unit tests.** `tests/unit/test_dd437_analysis_index_matches_trajectory.py`: 4 tests; 3 fail on `fcc1c06` (no `convert-tpr` call; the water clustering pass writes solute + water), the apo one passes on both by design. With the neighbouring DD-223, DD-224, DD-356 and prepare-trajectory tests: 69 passed on the fix.
- **Why the old tests did not see it.** `test_dd223_pbc_cluster.py` builds an apo-shaped system "on purpose" and runs against a fake `gmx`, so the complex branch had no test. DD-223's real-data check was a metal-free UOX run.
- **Not shown.** A real-GROMACS regression test in CI (the corpus data is untracked). Whether any user-facing output other than `whole.*` and `complex.tpr` differs under the fix (none was found; `clustered.xtc` is unchanged in size). A complex with a metal ion in a topology order other than Protein, Ion, ligand.
- **Where the evidence is.** `/mnt/d/Research_works/Dock2MD/Claude/experiments/reruns_2026-10/`: `dd223_repro/`, `dd224_water_repro/`, `dd437_package_check/{before_fcc1c06,after_fix}/result.json`, `scripts/`, and the VAL-011 workspace `c8_val011/prepared/run_output/`.
- **Related:** DD-437, DD-223, DD-224, DD-111, DD-201.

## EV-BENCH-275: re-runs after the frozen-code changes, on `fcc1c06`: the archived v1 corpus still describes the shipped protocol (9 of 9 `PROTOCOL_V1_VERIFIED`), the slow tier passes everything that can run, VAL-011 completes 1 ns, VAL-005's zinc site is not the crystal one in any of five runs, and three defects were found

- **Date and kind.** 2026-10-25 to 2026-10-26. Re-measurements on one tree; nothing was re-run for a number already measured after the change, and UOX was not re-run (DD-390). No frozen file, template or protocol value changed.
- **Tree.** `origin/main` `fcc1c06` (v0.4.0 + #449..#456) for every result below unless stated; source resolved with `PYTHONPATH=<worktree>/src` and `dock2md.__file__` printed. GROMACS 2026.3, dock2md conda env, CPU, `--nt 8`. The branch was fast-forwarded to `2b0e8d4` afterwards; `git diff fcc1c06 2b0e8d4` touches none of the code measured here except `md_receptor_extraction.py` and `md_run_orchestrator.py` (DD-436), which 1OYT and the corpus runs do not exercise (no altlocs).
- **1. Protocol identity of the archive.** `validation/archive_protocol_v1.py` on the manifest with an absolute `run_root`: **9 of 9 members `PROTOCOL_V1_VERIFIED`** (VAL-002, 003, 004, 005, 006, 010, 012, 013, 015). The current generator reproduces every archived `.mdp`, so the 2026-08-10 template change did not alter any v1 evidence. Negative control: the pre-DD-136 `VAL-003_1IEP/run_output` gives `PROTOCOL_DRIFT_DETECTED` on exactly the documented `rlist` and `tc-grps` lines.
- **2. `md_basic` -> `md_standard`.** DD-177 renamed `md_advanced.yaml` to `md_standard.yaml` (`09ebe6e`, 2026-08-17); the corpus 1 ns runs used `md_basic.yaml`, which set only temperature and length. The `.mdp` files generated from `md_standard`'s and `md_charmm`'s explicit protocol values equal those from the minimal config in all four stages (0 of 4 differ, each), through `ExecutionPolicy` -> `resolve_stage_settings` -> `generate_mdp`; the solvation defaults (cubic, 1.2 nm, 0.0 M, NA/CL) equal the template's and equal what the archived run recorded. The rename did not change the protocol. A stale leftover, `md_advanced.yaml` in `test_dd364_protocol_number_ranges.py`'s parametrize list (a silent skip), is removed.
- **3. Preparation, topology level.** VAL-002 re-prepared with `md_standard` on `fcc1c06`: `system.gro` 2,636 atoms and `system_ions.gro` 55,010 atoms, molecules Protein 1 / ligand 1 / SOL 17,456 / CL 6, all equal to the archived run.
- **4. Negative controls.** `validation.negative.runner` on `fcc1c06`: **9 of 10 refuse correctly**; NEG-006 fails as predicted (the Mo ion is stripped with a log warning). Unchanged from the record.
- **5. Wheel smoke.** A wheel built from `fcc1c06`, installed to an isolated target (no dependencies), ships `md_standard`, `md_apo` and `md_charmm`. `md init` then `md run --nt 8` from the wheel (VAL-002 inputs; 5,000 em steps, 2 ps nvt and npt, 10 ps production): all four stages completed, 6 frames at 0 to 10 ps. The manifest and `PROVENANCE.md` record the input SHA-256 values and they equal the files' (DD-393). `protocol_identity.py` differs from v1 only in the em step count that was shortened for the test. It also recorded `"backend_tool_version": "unknown"` (DD-439).
- **6. Slow tier (`pytest -m slow`).**
  - First run, 5 h 36 min: 84 passed, 29 skipped, 1 failed. The failure is `test_real_acpype_parameterization_end_to_end` (`backend_tool_version` `unknown`): `conda` was not on `PATH`. With `conda` added and nothing else changed it passes (DD-439).
  - The 29 skips were missing untracked real-data fixtures in a worktree (they live at the canonical repo root). With them linked, the 8 files re-ran: 20 passed, 10 skipped (the CGenFF `.str`/`.mol2` and `cgenff_charmm2gmx.py`, not on this machine), 4 failed and 6 errored. All 10 were `mdrun for stage 'em' timed out after 300.0s` while an 8-thread 1 ns MD run shared the CPU, and GROMACS said it was oversubscribed. Re-run alone, on an idle CPU: **10 passed** (20 min 52 s).
  - So every slow test that can run here passes on `fcc1c06`; 10 stay skipped for missing external CGenFF inputs. The ledger of the 29 skips is itself a finding: from a worktree the tier silently runs a quarter fewer tests unless the fixtures are linked.
- **7. VAL-005's zinc site, five v1 runs, 505 frames.** First shell of the Zn within 2.8 A, and the ligand atoms, per frame (MDAnalysis on `production.gro` + `.xtc`; the `.tpr` is tpx 138, unreadable by MDAnalysis 2.10): the sulfonamide **N1 is never within 2.6 A** (mean about 4.2 A); the sulfonamide **O1 holds the Zn** (1.75 to 2.62 A, at least 100 of 101 frames in every run); **Glu106 OE1 is in the first shell in every frame of every run**; His96 NE2 always; His94 NE2 and His119 ND1 intermittently (the original run's first shell is Glu106, His96 and O1 in 88 of 101 frames; the four DD-151 replicas have 4 or 5 members). This is the production-trajectory counterpart of DD-201's finding that the N1-Zn contact is already lost during minimisation (1.944 to 3.776 A on replica 05), and the ligand oxygen is the atom DD-201 section 8.8 flagged. VAL-005 must not be cited as MD reproducing the catalytic zinc site. The DD-201 pilot (a dummy-atom model) was not run: it needs a topology the package cannot produce.
- **8. Provenance recovery.** The package commit of Validation A is not recoverable (the dataset is on neither filesystem); it is bounded by `4329631` (DD-184, 2026-08-23) and `e6f43e4` (the regeneration record, 2026-08-24).
- **9. VAL-011 (DD-438).**
  - Derivation: `derive_complex_prepared.py`, all 13 checks pass (PDBFixer reported only ARG H75's six atoms missing; the first template placement overlapped GLU H77 CG at 1.77 A and failed the clash check, the chosen conformer is 3.65 A; the result is `complex_generic.pdb` plus exactly seven lines, sha256 `87cc28d6…9de3a`).
  - Preflight: `md prepare` on `complex_generic.pdb`: refused (`THR 147 -> GLY 150 (7.0 A)`, the DD-311 message, naming the `TER` route). On `complex_prepared.pdb`: exit 0; chain H in two molecules, THR 147 `OXT`, GLY 150 `H1`-`H3`, Na and Ca kept, net charge +6 neutralised with 6 Cl-, 52,725 atoms.
  - Run: `md run --nt 8`, shipped `md_standard`, 1 ns; em 41 s, nvt 3,820 s, npt 4,871 s, production 20,187 s (4.178 ns/day, with the slow tier sharing the CPU; not a benchmark). `PROTOCOL_V1_VERIFIED`.
  - The first analysis aborted (DD-437). With the fix, `md run --resume` completed it.
  - Analysis (the package's own trajectory, 101 frames): amidinium N3/N4 (they share C22, C-N 1.39 and 1.40 A) to Asp189 O 2.86 and 2.95 A (means), within 3.5 A in 100 of 101 frames; Gly216 hydrogen bond 101 of 101; ligand heavy-atom RMSD after backbone fit mean 0.07 nm, max 0.136 nm; backbone RMSD mean 0.086 nm, max 0.10 nm; THR 147 C to GLY 150 N 4.4 to 10.4 A (mean 6.2 A), no bond. The interaction table labels Tyr60A, Trp60D and Glu97A as `X:TYR60`, `X:TRP60`, `X:GLU97` (DD-440).
- **Dropped as already done.** Regenerating Validation D and Experiment B from the corrected data: `EV-BENCH-258`, `259`, `261` and `262` already did the reference-excluded recomputation, D2 minus D1, the EF/AUC secondaries, the DD-357 script fix and the 2D baseline; `EV-BENCH-251` measured the thrombin sensitivity of Experiment B (0.326 to 0.335 on one of 20 targets). The OpenMM-versus-GROMACS parity re-run was not done: OpenMM stays experimental in the paper's claims.
- **Not shown.** Anything about binding from VAL-011 (one 1 ns run). The Na and Ca sites of VAL-011 (outside the analysed group). The two-ion DD-201 model. Whether the DD-437 defect had hit any user run (none in the corpus). The remaining items of `HANDOFF_2026-10-20_reruns_after_frozen_code_changes.md`: the Colab fresh-runtime check, the CUDA OpenMM check, and R-02 at 410 compounds (inputs gone).
- **Where the evidence is.** `/mnt/d/Research_works/Dock2MD/Claude/experiments/reruns_2026-10/`: `c1_slow_*.xml`, `c2_val002_prep/`, `c3_wheel/`, `c7_neg_fcc1c06/`, `c8_val011/` (`prepared/run_output/` is the run; `raw/` the refusal), `c8_val011_derivation_report.json`, `dd223_repro/`, `dd224_water_repro/`, `dd437_package_check/`, `scripts/`. The scripts are also committed, as `validation/reruns_2026_10/` (`zn_his.py`, `zn_n1.py`, `mdp_default_equality.py`, `val011_checks.py`, the replay scripts) and `validation/systems/VAL-011_1OYT_FSN/derive_complex_prepared.py`.
- **Related:** DD-437, DD-438, DD-439, DD-440, DD-154, DD-201, DD-177, DD-390, DD-393, `EV-BENCH-274`.


## EV-BENCH-276: DD-442 replica study -- 12 of 12 five-nanosecond Protocol v1 runs completed on one L4 and were scored; VAL-004 replica 1 changed pose while keeping its anchoring contact, VAL-006 replica 2 lost the ASP25 hydrogen bond

- **Question and rule.** Whether the contacts the corpus records for VAL-003, VAL-004, VAL-006 and VAL-010 persist over 5 ns, in three replicas each, under thresholds fixed before any run (`validation/replicas_2026_11/manifest.yaml`, `DESIGN.md` section 4, anchor merge commit `d2461e156fe58c5977a3f142cadccf39c909d95e`): contact occupancy >= 0.50, median ligand heavy-atom RMSD to the start pose <= 0.40 nm (pocket C-alpha fit), no frame above 1.0 nm, a system holds a contact if >= 2 of the counted replicas hold it.
- **Tree and machine.** Runs: Dock2MD clone at `d0b7d20d91f679623b09425dbdf028ef585b7e49` (`git diff d2461e1 d0b7d20 -- src` empty), GROMACS 2026.3-conda_forge `nompi_cuda`, one NVIDIA L4 (driver 615.71.10), `--device gpu --threads 8`, Open Babel 3.2.1, shipped `md_standard`, `protocol.version: v1`, seeds 61011-61013, 61021-61023, 61031-61033, 61041-61043. Order replica-major, 2026-10-28 19:02 to 2026-10-29 04:09 UTC (9 h 07 min for twelve runs). Throughput per run: VAL-004 346-355, VAL-006 221-223, VAL-003 186, VAL-010 140.5-141.1 ns/day.
- **Completion.** 12 of 12: exit 0, `PROTOCOL_V1_VERIFIED`, 501 frames, an occupancy table; none failed, none interrupted, no retry, no reserve run. The verdict certifies the `.mdp` files only.
- **Results** (`validation/replicas_2026_11/results.json`):

| system | endpoint | replicas holding (occupancy per replica) | per replica | verdict |
|---|---|---|---|---|
| VAL-003 | MET318 hydrogen_bond (primary) | 3/3 (0.998, 1.000, 1.000) | | |
| VAL-003 | ligand RMSD, pocket C-alpha fit, median / max (nm) | | 0.231, 0.123, 0.157 / 0.325, 0.210, 0.288 | pose kept 3/3; no excursion 3/3 |
| VAL-004 | ASP27 salt_bridge (primary) | 3/3 (0.966, 1.000, 1.000) | | |
| VAL-004 | ligand RMSD, pocket C-alpha fit, median / max (nm) | | 0.865, 0.343, 0.244 / 1.104, 0.559, 0.783 | pose kept 2/3; no excursion 2/3 |
| VAL-006 | ASP25 hydrogen_bond (primary) | 2/3 (0.994, 0.379, 0.986) | | |
| VAL-006 | ASP29 hydrogen_bond (primary) | 3/3 (1.000, 0.906, 0.974) | | |
| VAL-006 | ligand RMSD, pocket C-alpha fit, median / max (nm) | | 0.207, 0.213, 0.236 / 0.278, 0.391, 0.280 | pose kept 3/3; no excursion 3/3 |
| VAL-010 | PHE295 hydrogen_bond (primary) | 3/3 (0.996, 0.994, 0.996) | | |
| VAL-010 | TYR337 pi_cation (secondary) | 0/3 (0.000, 0.000, 0.000) | | |
| VAL-010 | ligand RMSD, pocket C-alpha fit, median / max (nm) | | 0.151, 0.205, 0.260 / 0.257, 0.316, 0.322 | pose kept 3/3; no excursion 3/3 |

- **Looked at, from the per-frame tables (`ligand_rmsd.csv`, `ligand_com.csv`, `frame_interactions.csv`); the trajectories were not looked at visually.**
  - VAL-004 replica 1 (seed 61021): the ligand's centre of mass moves 0.1 -> 0.26 -> 0.49 -> 0.51 -> 0.48 nm (per-ns mean; max 0.64 nm) and stays there, while the ASP27 salt bridge is present in 100, 100, 100, 83 and 100% of frames per nanosecond. A rearrangement within the site that keeps the anchoring contact, not unbinding; the excursion check cannot tell a moved body from a flexible tail and no symmetry correction is applied. Replicas 2 and 3 move less (COM max 0.21 and 0.52 nm).
  - VAL-006 replica 2 (seed 61032): the ligand stays (COM max 0.18 nm; package ligand RMSD plateaus near 0.4 nm) but the ASP25 hydrogen bond is present in 100, 80, 37, 48 and 34% of frames per nanosecond; replicas 1 and 3 hold it in 97-100% throughout. ASP29 is held (0.906). Labels are chain-merged, so "either chain" (DD-440).
  - VAL-010 TYR337 `pi_cation` 0.0 in all three, as expected (secondary, no verdict).
- **Reproduction.** `results.json` was produced on the VM from the full workspaces. It was re-scored from the retained archive (`study_light.tar.gz`, sha256 `3e1591134139f8a6115421b04d194e0e9cde279c06afa50020eb70df0d31d660`) on a different machine (Python 3.12, MDAnalysis from the `dock2md` conda env, tree `f75f6b3`): one differing field of the whole file, `scorer_tree_head`.
- **Departures** (all in `validation/replicas_2026_11/DEVIATIONS.md`, rows 3 to 12): zone `northamerica-northeast2-a` after stockouts elsewhere; preflight (b) at 0.02 ns because the package refuses 0.01 ns; **preflight (c) failed and its continuation half was waived** (DD-445: in an interruption about 35 s into production, before mdrun's first 15-minute checkpoint, `--resume` restarted production from step 0), with `run_study.sh` changed so no run is resumed in place; AmberTools version recorded with `conda` on PATH (DD-439); runs on `d0b7d20`; only light outputs kept (row 11). No interruption occurred, so the waiver was never exercised.
- **Not shown.** That GPU and the archived CPU runs are equivalent (hardware, kernels, `-update gpu`, commit and, for VAL-010, input all differ; recorded, not corrected). Anything about docked poses for VAL-004 and VAL-006 (crystal-pose starts). That the pose change in VAL-004 replica 1 is physical rather than a force-field or GPU artefact (one replica of three). Any raw-PLIP re-scoring or solvated-trajectory re-analysis (the raw trajectories and per-frame PLIP folders were deleted; `whole.xtc` of every run is kept). Whether 5 ns says anything about longer-time stability. The manuscript's scope sentence ("preparation and short-term stability") is unchanged by this entry; revisiting it is the owner's call.
- **Where the evidence is.** `/mnt/d/Research_works/Dock2MD/Claude/experiments/replicas_2026-11/study_output/` (`study_minimal.tar.gz`, sha256 `988474de18c18b70d322106f234336c02bc5fba73813443d7bf6f1921fd2851d`; `results.json`; scorer output; console log), `vm_preflight_2026-10-28/` (preflight evidence), and Google Drive `d2m_archive:Dock2MD_replicas_2026-11/` (`study_light.tar.gz` with the 12 `whole.xtc`, plus the minimal set; `rclone check` 0 differences).
- **Related:** DD-442, DD-443, DD-445, DD-440, DD-439, DD-406, DD-151, `EV-BENCH-247`, `EV-BENCH-275`.


## EV-BENCH-277: Validation G oracle re-score (DD-446, DD-447) -- the whole 103-versus-49 gap between Dock2MD and Open Babel `-p 7.4` is formal-charge disagreement with a neutral reference; no heavy-atom difference is detected (102 versus 103, p = 1.0; Arm 1 has two bond-order errors, Arm 2 none); under a pH 7.4 target the S4 stratum inverts

- **Question and rule.** The Tier-2 oracle of `EV-BENCH-230`/`231` checked per-atom formal charge against the CCD, while `BENCHMARK_DESIGN.md` §13.5 also required the pH 7.4 state (DD-446). What do the stored outputs say if the charge is set aside, or if the cohort's own pH 7.4 target is applied? Variants, gate, analysis rules and the reading of every outcome were frozen and pushed before any variant was computed: `docs/validation/VAL_G_ORACLE_RESCORE_FREEZE.md` (commit `bdb2976`, branch `worktree-prepub-readiness`).
- **Tree and inputs.** Dock2MD `bdb2976` on `27c39e1` (`validation/` and `docs/` only; `src/` and `stage3_execution_harness.py` unchanged). Stored outputs, no re-run: `D:/Research_works/Dock2MD/validation_g/stage3_rerun_208/` (arms 1-3, the `EV-BENCH-230` run) and `template_comparator/` (arms 2, 4, 5, `EV-BENCH-231`). Input hashes are in the freeze and in the result file.
- **Gate 0 passed.** The executed oracle (V0) recomputed from the stored SDFs equals the recorded `tier2_faithful` for all 648 scored arm-systems (arms 1-3: 108 per arm; comparator arms 2, 4, 5: 108 per arm). The `EV-BENCH-230` totals are reproduced exactly (Arm 2 103, Arm 1 49, Arm 3 50, each of 120).
- **Results** (`P_MD = T1 and T2-variant`; n = 120, `TOOL_LIMIT` invalid; the E = 108 contrasts have the same discordant counts):

| variant | Arm 1 | Arm 2 | Arm 3 | Arm 2 vs Arm 1 (Arm 2 only : Arm 1 only; exact p) |
|---|---|---|---|---|
| V0 executed oracle | 49 | 103 | 50 | 54 : 0; p < 1e-6 |
| V1 protonation-insensitive | 102 | 103 | 102 | 3 : 2; p = 1.0 |
| V2a V1 and net charge = frozen manifest target | 61 | 81 | 62 | 35 : 15; p = 0.0066 |
| V2b V2a with the four named DD-447 corrections | 65 | 83 | 66 | 34 : 16; p = 0.015 |

  Comparator arms (n = 108), Arm 2 against Arm 4 / Arm 5: V0 and V1 identical, discordant 4 : 5 (p = 1.0) and 3 : 6 (p = 0.51); V2a 3 : 5 (p = 0.73) and 2 : 6 (p = 0.29); V2b the same as V2a.
- **What V1 shows.** Of Arm 1's 56 `PARAM_CORRUPT`, **53 are pure formal-charge disagreements** (V0 fails, V1 passes) and 3 also fail V1: `9HVX_A1IYF` and `9GM4_A1IM0` (bond orders, shared by Arms 1, 3 and 5; the two "bond order" errors of `EV-BENCH-230`) and `8GZV_GDP` (the phosphate pseudo-stereo oracle artefact of `EV-BENCH-228`, present in every arm including Arm 2 and Arm 4, and also a charge failure under V0). A fourth charge-only system, `9CY2_JD5`, is a `PARAM_FAIL` (so V0-fail/V1-pass over all scored Arm 1 outputs is 54; Arm 3: 52 corrupt + 2 failed). Arm 2 has none. The V1 discordants (Arm 2 only 3 : Arm 1 only 2) are the two bond-order systems and one Arm 1 T1 failure, against two Arm 2 T1 failures: a **detectable** heavy-atom difference of two bond-order errors for Arm 1 and none for Arm 2, but no significant one. The freeze set no equivalence margin, so "equivalent" is not claimed. **Per the freeze, the manuscript may not claim that Dock2MD preserves heavy-atom chemistry better than conventional preparation; `103/120 against 49/120` is "agreement with the CCD reference protonation state".**
- **What V2 shows, and what it does not.** Dock2MD assigns the CCD charge, so Arm 2 is net neutral in 107 of the 108 scored systems and +1 in `8K5J_AVJ`, exactly as its CCD (85 systems have target 0; of the 23 with a nonzero target, 22 are neutral and V2 counts them as wrong). In **S4**, V2a gives Arm 2 0/20 against Arm 1 12/20, and V2b 3/20 against 15/20: the stratum chosen for its pH 7.4 charge inverts. Overall V2 still favours Arm 2, but only because the frozen target is incomplete: Arm 1's `-p 7.4` charge disagrees with the manifest target in 43 of 108 systems, 35 of them ligands the manifest rule calls neutral that Open Babel ionises (net −4 to +2; probably phosphates and amines, which `compute_physiological_formal_charge` ignores, DD-447; the groups were not identified here). V2 is a net-charge check, so a zwitterion passes trivially. **V2 therefore does not establish that either arm has the right pH 7.4 state; it shows that the benchmark cannot, and that Dock2MD reproduces the reference's state and models no ionisation (DN-002).**
- **No difference between Arm 2 and the template-aware arms is detected under any variant** (Arm 2 against Arm 4 and Arm 5; no equivalence margin was set).
- **Deviations and defects of this analysis, disclosed.**
  - *Reference-hash check.* The re-score script compared the manifest's `ccd_sha256` with the RDKit-rewritten `common/<CCD>_ideal.sdf`, which can never match, and listed 115 systems as mismatches in `val_g_oracle_rescore_dd446.json` (`gate0.reference_sha256_mismatches`). That field is a defect of the check, not a finding about the data; the file was not edited. The check that was meant is `validation/check_val_g_reference_provenance.py` (`val_g_reference_provenance_dd446.json`): the originally cached SDF equals the manifest hash in **115 of 115** systems, and the rewritten copy is the same molecule (canonical SMILES and net charge) in **115 of 115**. The five absent systems are the five that reached no reference (tool limit).
  - *Not changed by this entry:* every `EV-BENCH-230`/`231` number. Arm 3 repeats Arm 1 (same Open Babel call on the same input) and is not a second confirmation. Arms 1, 3 and 5 received bond multiplicity from `CONECT` records, so they were not coordinate-only (`EV-BENCH-231`). The 39 comparator ACPYPE timeouts stand as recorded; they were not re-run.
- **Correction to `EV-BENCH-231`.** Its finding calls the neutral-versus-pH 7.4 choice "a modelling choice the benchmark fixed by construction". The pre-data specification and the cohort manifest fixed the opposite for ligands with clear pKa values, and fixed it inconsistently (DD-446). The sentence should be read as superseded by this entry; `EV-BENCH-231` stands as written.
- **Not usable:** V2a or V2b as a measure of correct pH 7.4 chemistry; any statement that Arm 1 "produced silent chemical errors" on the strength of formal-charge differences alone; any statement that the S4 stratum holds 20 charged ligands (17 are; DD-447).
- **Where the evidence is.** `validation/data/reports/val_g_oracle_rescore_dd446.json` (per-system, all variants, hashes), `val_g_reference_provenance_dd446.json`, the freeze, `validation/rescore_val_g_oracle_variants.py`, `tests/unit/test_val_g_oracle_rescore.py`.
- **Related:** DD-446, DD-447, DN-002, `EV-BENCH-228`, `EV-BENCH-230`, `EV-BENCH-231`, `EV-BENCH-232`.


## EV-BENCH-278: negative controls re-measured on the publication-readiness tree: 9 of 10 refuse correctly with GROMACS on `PATH`; NEG-006 still fails; the count the manuscript Limitations text cites (5 of 10) is stale

- **Claim.** `python -m validation.negative.runner` on the tree of `EV-BENCH-277` (`27c39e1` plus `validation/` and `docs/` only; `git diff 27c39e1 -- src` is empty) refuses **9 of the 10 implemented controls correctly**. NEG-006 fails: a Mo ion coordinated by CYS A 25 SG (2.4 A) is stripped from the receptor with a log warning, because DD-201's gate scans only its fixed metal list (`METALS`). NEG-011 (membrane protein or nucleic-acid complex) has no implementation, so the registry holds 11 entries and the runner evaluates 10.
- **PATH dependence, recorded.** With no `gmx` on `PATH` the first run reported **8 of 10**: NEG-005 (selenomethionine written as `HETATM`) failed with "no gmx binary to observe pdb2gmx's refusal". With `/usr/local/gromacs/bin` appended, NEG-005 passed. The control's refusal comes from `pdb2gmx`, so the control needs GROMACS to be observed; "8 of 10" was a missing tool, not a product result. Quote the count with the condition.
- **Reconciles two records.** `EV-BENCH-275` item 4 (9 of 10 at `fcc1c06`) is confirmed at this tree. The manuscript's `LIMITATIONS_VALIDATION.md` paragraph "Negative controls found input classes that are not yet refused (added 2026-10-23; DD-430 to DD-433)" counts five of ten and lists three unrefused classes; it predates DD-431 to DD-434 and is stale (corrected in the manuscript repo by a separate commit that cites this entry).
- **Status.** Every NEG entry in `validation/corpus.yaml` is still `candidate`; the controls are regression checks, not admitted corpus systems.
- **Where.** Per-case reports were written to a scratch directory and are not kept; the runner regenerates them (`--output-dir`).
- **Related:** DD-201, DD-202, DD-430 to DD-434, `EV-BENCH-275`, `EV-BENCH-277`.


## EV-BENCH-279: Validation F Population C (N=472 fresh deposits, one frozen pass): 453 built, 16 refused, 3 crashed; the frozen output check flags 9 of 437 consistent-stratum builds (2.06%), and all 10 flags trace, on post hoc review, to the wwPDB's published InChI disagreeing with its own ideal SDF; all 6 genuine stereoisomer deposits were refused

- **Claim.** On 472 X-ray deposits released 2026-01-01 to 2026-10-31 that no earlier analysis named (449 whose stereo matches the CCD by an independent pre-screen, 23 that did not; 50 released after the 2026-09-25 fix), one pass of `dock2md build --mode md -l <CCD>_ideal.sdf` gives **453 success, 16 refused, 3 crashed** (95.97% / 3.39% / 0.64%; exact 95% intervals 93.8-97.6, 1.9-5.4, 0.1-1.8). Refusals and crashes are not pooled.
  - **Gate.** The label-independent RDKit deposit check finds **6 deposits that really are another stereoisomer than their CCD; all 6 were refused** ("the pose's coordinates invert N stereo element(s) the reference chemistry declares"), 0 built: 5 in the discordant stratum and 1 (36WN_GRG, two E/Z inversions) in the consistent stratum, which the pre-screen had called matching. A further 9 successful builds (3 consistent, 6 discordant) differ only at a symmetric phosphorus centre, which the freeze excludes (DD-217 invariant 4). With 6 cases the exact 95% lower bound on the gate's refusal rate is 54%, so this is not a sensitivity estimate.
  - **Frozen primary endpoint (stated first, as written).** Open Babel's InChI of the built ligand disagrees with the wwPDB's published InChI stereo layers in **9 of 437 successful builds in the consistent stratum (2.06%, exact 95% interval 0.95-3.87%)**, plus 1 of 16 in the discordant stratum. 33 successful builds are undetermined (the constitution layer differs, a tautomer representation).
  - **Adjudication of those 10 (post hoc, labelled, both labels kept).** In all 10 the built ligand's heavy-atom coordinates equal the deposit's (max delta 0.0 A) and the RDKit placement of the CCD ideal graph on the output reproduces the CCD stereoisomer. In all 10 the Open Babel InChI of the **CCD ideal SDF Dock2MD was given equals the InChI of the output**; the wwPDB published descriptor is what differs from its own ideal SDF (DD-451), while the descriptor and the output agree through the constitution and hydrogen layers (`/c`, `/h`) and differ only in `/b`, `/t` and `/m`. For 9RAY_A1JD1 the first attempt gave no InChI because the ideal SDF writes chlorine as `CL`, which Open Babel rejects as an unknown element; with the spelling corrected in a scratch copy its InChI is `/t23-/m0`, equal to the output. **So no successful build was found to change stereo relative to the supplied reference (post hoc: 0 of 437 consistent-stratum builds, exact 95% upper bound about 0.84%), and the 10 are reference inconsistencies, not build errors.** The adjudication is not an endpoint the freeze set, and its RDKit half is not independent of the deposit check.
- **Tree and machine.** Dock2MD `src/` identical to `27c39e1`; `dock2md 0.4.0` run with this worktree's `src` first on `PYTHONPATH` (`dock2md.__file__` checked); freeze commit `e658bc7` pushed before the run; Open Babel 3.1.0, GROMACS on `PATH`; 8 workers, 900 s timeout, one pass, no retry or replacement. The run took well under an hour.
- **Outcomes in detail.**
  - Refused 16: 6 stereo inversion (the gate), 1 stereo ambiguity (a twisted double bond; deposit matches its CCD), 4 DD-040 metal (hydrogen optimisation refused by design), 5 hydrogen placement ("hydrogens are misplaced"; deposit matches its CCD). Refusals with the deposit matching the CCD: 10, of which 1 is a stereo rule and 9 are not stereo refusals.
  - Crashed 3: 2 receptor-parse failures (13CH, 9Z69: photosystem II entries of more than 100,000 atoms) and 1 pose/reference mismatch (9ZUZ_A1C32), which was root-caused afterwards as two package defects (DD-452 addendum, DD-454, DD-455); the recorded outcome stays `crashed`.
  - **Driver label defect (DD-450).** The driver recorded 453 / 18 / 1 because it binned the two receptor-parse failures as refusals. The freeze defines an input fault as a crash and Population B did the same (`EV-BENCH-222`), so the corrected counts are 453 / 16 / 3. The raw labels are kept in the report beside the corrected ones; nothing was re-run.
  - By stratum (corrected): consistent 437 / 9 / 3, discrepant 16 / 7 / 0. Of the 23 discordant, the deposit check confirms 11 as different (5 genuine, 6 phosphate-only); 12 do not differ (the pre-screen and the deposit check disagree there). The consistent stratum holds 1 genuine difference (36WN_GRG, refused) and 3 phosphate-only ones (31LR, 9N2P, 9U7Z, all built).
  - **Exact 95% intervals the freeze asked for.** Primary endpoint over all 449 consistent deposits: 9/449 = 2.00% [0.92, 3.77]. Consistent stratum: success 437/449 = 97.33% [95.38, 98.61], refused 9/449 = 2.00% [0.92, 3.77], crashed 3/449 = 0.67% [0.14, 1.94]. Discordant: success 16/23 = 69.57% [47.08, 86.79], refused 7/23 = 30.43% [13.21, 52.92]. Post-fix subset: success 45/50 = 90.00% [78.19, 96.67], refused 5/50 = 10.00% [3.33, 21.81].
  - **Strictly post-fix subset (50):** 45 success, 5 refused, 0 events.
- **Freshness, stated precisely.** The cohort is "named in no earlier manifest, corpus or population". It is not "never touched by an earlier pipeline": 164 of the 472 PDB ids already had an mmCIF in Validation G's stage-3 download cache (and 215 of 423 CCD ids an ideal SDF in its cache), downloaded for a candidate pool but never named in a manifest. The freeze's phrase "no earlier analysis named or examined" is to be read in that narrower sense.
- **What it supports.** On fresh, parseable, one-per-target 2026 X-ray deposits: no silent stereo change, and the gate refused the stereoisomer deposits it met (6 of 6; a small number). The completion rate (96%) and the refusal reasons are reported beside it.
- **What it does not support.** Deposits the independent pre-screen could not parse (91 were excluded, DD-449), more than one entry per target, anything but X-ray 2026 structures, or a claim about the discordant stratum beyond 6 genuine cases. The consistent-stratum refusals and crashes are not stereo findings. The InChI check needs a consistent reference; the published descriptor is not one for 10 of the 453 successful builds (DD-451), and it is blind to stereo in small rings and to atropisomers.
- **Where the evidence is.** `validation/data/reports/val_f_population_c_report.json` (per-system, both labels, hashes); freeze `docs/validation/VAL_F_POPULATION_C_FREEZE.md`; manifest sha256 `6fe14ac33749466731e717900f71ca27bb6ef6ded68c3ab7b7d49bd87be5f197`; raw outputs, checkpoint, `popc_D_deposit_check.json`, `popc_O_inchi.json` and the 472 build directories on `D:/Research_works/Dock2MD/validation_f_c/population_c_production/`.
- **Related:** DD-242, DD-448, DD-449, DD-450, DD-451, DD-452, `EV-BENCH-222`.


## EV-BENCH-280: Validation A's dataset is present and verifies byte for byte, and its package commit is recorded in its own run manifests (`8dbc52c`, source identical to the DD-184 merge `4329631`); two earlier records saying otherwise are corrected

- **Claim.** The Validation A campaign (the DEKOIS dock → screen → checksum run, 21 targets, 8,420 Vina poses, `BENCHMARK_DESIGN.md` §2.1) is intact at `D:/Research_works/Dock2MD/benchmark_data/campaign/DEKOIS/`, and the package state it ran on is recoverable.
  - **Integrity re-verified (2026-10-31).** `sha256sum -c` over each of the 21 targets' `checksums.sha256`, `checksums_prefix184_baseline.sha256` and `checksums_multipose.sha256`: **68,309 files OK, 0 failed, 0 missing**. Without the 317 multipose files that is **67,992**, the figure `BENCHMARK_DESIGN.md` §2.1 states, so the original verification reproduces exactly. The 21 targets are those listed in `checksums_multipose_summary.json`.
  - **Package commit.** Every one of the 21 targets' `screen_out/run_manifest.json` records `provenance.dock2md_git_commit = 8dbc52c` (`dock2md_version` 0.2.0, RDKit 2025.9.5, PLIP 3.0.0, Python 3.12.13). `8dbc52c` is a branch commit of the DD-184 parser fix (2026-08-23 16:07 +06; on `worktree-dd-meeko-macrocycle-glue-parse` and `pr/36`), **not an ancestor of `main`**. `git diff 8dbc52c 4329631 -- src` is empty, where `4329631` is the squash merge of that fix to `main` (#36, 16:20 the same day). So the campaign ran on a `src/` tree byte-identical to `main` at `4329631`; cite `4329631`.
  - One more `screen_out` manifest, target `ar`, records `b59c83d` (2026-08-21, before DD-184; `src/` differs by 118 diff lines). `ar` is not one of the 21 Validation A targets.
- **Corrects.** `EV-BENCH-275` item 8 ("the package commit of Validation A is not recoverable (the dataset is on neither filesystem)") is wrong on both counts. The manuscript's `PUBLICATION_SCOPE.md` code-provenance row for Validation A ("not recorded") is out of date.
- **Not checked.** The two GNINA manifests in the same directory (`gnina_rescore_pose1_MANIFEST`, `gnina_step0_redock_MANIFEST`) use paths relative to base directories that were not found under those names; they belong to the GNINA rescoring arms, not to Validation A, and were not verified. The poses were not re-docked or re-scored, so this is provenance and integrity, not a re-measurement of the 0.01% reconstruction-failure rate.
- **Where.** The re-verification script and per-target counts were run from the job scratch directory; the counts above are the record. Dataset: `D:/Research_works/Dock2MD/benchmark_data/campaign/DEKOIS/`.
- **Related:** DD-184, `EV-BENCH-275`, `BENCHMARK_DESIGN.md` §2.1.

## EV-BENCH-281: Validation G ACPYPE timeout supplement (DD-453) -- 48 of the 49 arm-systems that timed out at 600 s parameterise when given 3600 s; the Arm 2 against Arm 1 contrast does not change, and the Arm 2 against Arm 4 / Arm 5 discordances shrink and stay non-significant (descriptive; no equivalence is claimed)

- **Question and rule.** `EV-BENCH-230`/`231` recorded 49 arm-systems (21 systems) as `PARAM_FAIL`, every one an ACPYPE 600 s timeout, on a loaded host. What do the Validation G contrasts look like when each is re-run once with 3600 s? Design, inputs, hashes and the reading of every outcome were frozen before any of them ran: `docs/validation/VAL_G_TIMEOUT_RERUN_FREEZE.md`. The recorded results of `EV-BENCH-230`/`231` stay the results of record; this is a labelled supplement.
- **Method.** Unchanged `AcpypeDispatcher`, `acpype -c bcc -a gaff2 -n <recorded net charge>`, one run per arm-system, 3600 s timeout, 4 workers, env `dock2md-ci`. `P_MD = T1 and T2-variant` with T1 replaced by the re-run outcome for the 49 arm-systems and unchanged elsewhere; T2 is the stored value of `EV-BENCH-277`. Exact two-sided McNemar contrasts. No docking, no T2 re-evaluation, no stored output edited. Per-arm-system results: `D:/Research_works/Dock2MD/validation_g/timeout_rerun_dd453/results/*.json` (49 files); analysis: `validation/data/reports/val_g_param_timeout_rerun_dd453.json`.
- **Re-run outcomes.** 49 of 49 ran. **48 parameterise (T1 valid); 1 still fails: `208_9CY2_JD5_arm1`, ACPYPE timed out again at 3600.3 s** (net charge -4). It is reported as a genuine ACPYPE failure of that ligand, not retried and not replaced. Its Arm 3 counterpart parameterised at 3501.6 s, close to the same limit, so this ligand sits at the edge of what ACPYPE completes in an hour on this host under load 22-25; whether that is a property of the ligand or of the load is not separable here.
- **Host load.** The load average rose from 3.4 at the start to between 11.5 and 29.5 at job ends on a 14-CPU host, so this was **not an idle host**. CI runs overlapped the run (02:33-03:26 and 04:30-04:49 UTC), and the smoke run of `208_29AK_A1J1V_arm2` took 356 s against 1481.8 s here, so load from other work contributed alongside the 4 workers. 11 of the 48 finished in under 600 s although the load average at the end of their jobs was 11.5-29.5 (median 1178 s; 6 took 1800 s or more), so the recorded timeouts were partly load and partly ligand cost. Whether the one remaining failure would pass on a quiet host is not known.
- **Results** (`P_MD`, recorded : supplement; arm counts of 120 for arms 1-3 and of 108 for the comparator arms):

| variant | Arm 1 | Arm 2 | Arm 3 | cmp Arm 2 | cmp Arm 4 | cmp Arm 5 |
|---|---|---|---|---|---|---|
| V0 | 49 : 51 | 103 : 107 | 50 : 51 | 92 : 107 | 93 : 107 | 95 : 105 |
| V1 | 102 : 104 | 103 : 107 | 102 : 105 | 92 : 107 | 93 : 107 | 95 : 105 |
| V2a | 61 : 63 | 81 : 85 | 62 : 63 | 71 : 85 | 73 : 85 | 75 : 83 |
| V2b | 65 : 67 | 83 : 87 | 66 : 67 | 73 : 87 | 75 : 87 | 77 : 85 |

| contrast (Arm 2 only : other only; exact p) | recorded | supplement |
|---|---|---|
| V0 Arm 2 vs Arm 1 (n = 120) | 54 : 0; p < 1e-6 | 56 : 0; p < 1e-6 |
| V0 Arm 2 vs Arm 3 | 54 : 1; p < 1e-6 | 56 : 0; p < 1e-6 |
| V1 Arm 2 vs Arm 1 | 3 : 2; p = 1.0 | 3 : 0; p = 0.25 |
| V1 Arm 2 vs Arm 3 | 3 : 2; p = 1.0 | 2 : 0; p = 0.5 |
| V2a Arm 2 vs Arm 1 | 35 : 15; p = 0.0066 | 37 : 15; p = 0.0032 |
| V2b Arm 2 vs Arm 1 | 34 : 16; p = 0.015 | 36 : 16; p = 0.0078 |
| V2a Arm 2 vs Arm 3 | 35 : 16; p = 0.011 | 37 : 15; p = 0.0032 |
| V2b Arm 2 vs Arm 3 | 34 : 17; p = 0.024 | 36 : 16; p = 0.0078 |
| V0/V1 comparator Arm 2 vs Arm 4 (n = 108) | 4 : 5; p = 1.0 | 0 : 0; p = 1.0 |
| V0/V1 comparator Arm 2 vs Arm 5 | 3 : 6; p = 0.51 | 2 : 0; p = 0.5 |
| V2a/V2b comparator Arm 2 vs Arm 4 | 3 : 5; p = 0.73 | 0 : 0; p = 1.0 |
| V2a/V2b comparator Arm 2 vs Arm 5 | 2 : 6; p = 0.29 | 2 : 0; p = 0.5 |

- **Reading, by the frozen rules.**
  - The headline contrast, Arm 2 against Arm 1 under V0, does not change in kind (54 : 0 becomes 56 : 0; p < 1e-6 both). The primary stays the recorded value; the supplement is a sensitivity result that agrees.
  - Under V1 (the protonation-insensitive oracle) no Arm 2 against Arm 1 or Arm 3 difference is detected before or after (p = 1.0 recorded, 0.25 and 0.5 supplement). The supplement moves the discordances toward Arm 2 (3 : 0, 2 : 0) but not to significance; read it as unchanged. Of the 3 Arm 2-only discordances against Arm 1, one (`9CY2_JD5`) is the remaining timeout and two (`9HVX_A1IYF`, `9GM4_A1IM0`) are Arm 1 bond-order errors; `9CY2_JD5` fails T2 under V0, V2a and V2b, so its timeout matters only under V1.
  - V2a and V2b keep the Arm 2 advantage and the supplement strengthens its p values (0.0066 to 0.0032; 0.015 to 0.0078), because Arm 2 gained 4 successes, Arm 1 gained 2 and Arm 3 gained 1; the Arm 2 vs Arm 3 contrasts move the same way (0.011 to 0.0032; 0.024 to 0.0078).
  - The comparator discordances shrink from 9 to 0 (Arm 4) and from 9 to 2 (Arm 5), and the contrasts stay non-significant. By the frozen rule the **timeout** caveat may be dropped from a sentence that quotes the supplement: none of the 39 comparator arm-systems timed out at 3600 s, and comparator `P_MD` then equals the T2-only counts (107 / 107 / 105), so "no difference is detected" is now purely a T2 statement. Sentences that quote the recorded 92 / 93 / 95 keep the caveat, since those stay the results of record, and the supplement host was itself loaded. The sentence is **not** "equivalent": no equivalence margin was set; with 0 and 2 discordances of 108 the two-sided 95% Clopper-Pearson upper limits on the discordance rate, computed after the data were seen, are 3.4% and 6.5% (the discordance rate bounds the absolute difference in `P_MD`; for the results of record, 9 of 108, the same limit is 15.2%); they describe this cohort and one run on a loaded host; a McNemar test on 2 discordances cannot reach significance (minimum p = 0.5 exact), so "stays non-significant" was guaranteed and carries little information.
  - The 2 remaining Arm 2-only : Arm 5 discordances are `9HVX_A1IYF` (Arm 2 a recorded timeout, now valid; Arm 5 bond-order `PARAM_CORRUPT`, hidden in the record because both arms had failed) and `9GM4_A1IM0` (the non-timeout discordance already named in `EV-BENCH-231`). Both are genuine Arm 5 chemistry failures, not timeouts.
  - Selection: the 49 are exactly the arm-systems that hit the 600 s limit on a loaded host, so arm-systems that passed at 600 s are not re-counted; that is harmless, since they would pass again.
  - Design check (Opus review, re-derived from the raw JSON): the stored T2 is valid for these arm-systems (all 49 have `scored: true` and a full variant set computed on the arm SDF independently of ACPYPE), so the supplement can only add T1 successes, which is the intended counterfactual.
- **Corrects / supersedes (as of this entry).** `EV-BENCH-230`/`231` stay the results of record, but statements that the timeouts were host load rather than chemistry, and the line in `EV-BENCH-277` that the 39 comparator timeouts "were not re-run", are superseded for the supplement. `DD-453`'s heading, the script docstring and the result file's `study` field say "idle host", which is inaccurate. `DD-453` and freeze section 1 infer from the 356 s smoke run that 600 s was too short for that ligand, but 356 s is under 600 s; the inference does not follow. The template-comparator freeze pre-specified "not significant means equivalent", which conflicts with the DD-453 rule that nothing is called equivalent; manuscript sentences that say "equivalent" need an owner decision.
- **Not done.** The CONECT-stripped Arm 1/3 re-run and the wrong-pose MD control are separate optional studies and are not part of this supplement.
- **Related:** DD-453, `EV-BENCH-230`, `EV-BENCH-231`, `EV-BENCH-277`.

## EV-BENCH-282: negative controls after the DD-456 gate merged -- 10 of 10 implemented controls refuse correctly with GROMACS on `PATH`; NEG-006, the one that failed in `EV-BENCH-275` and `EV-BENCH-278`, now refuses

- **Claim.** `python -m validation.negative.runner` on a tree whose `src/` and `validation/negative/` are identical to `origin/main` `a8c2fd8` (the merge of #475, DD-456; `git diff a8c2fd8 HEAD -- src validation/negative` is empty; branch `worktree-prepub-readiness` at `d796bbe`, run 2026-10-31 15:24 +06 with this worktree's `src` first on `PYTHONPATH`) reports **PASS for NEG-001 to NEG-010: "10 of 10 refused correctly"**. NEG-006 (a Mo ion coordinated by CYS A 25 SG at 2.4 A) was stripped from the receptor with a log warning at `fcc1c06` and `27c39e1`; DD-456's gate now refuses it at the structure gate.
- **Condition, as in `EV-BENCH-278`.** `/usr/local/gromacs/bin` was appended to `PATH`. NEG-005 observes `pdb2gmx`'s refusal and needs GROMACS. The run without `gmx` on `PATH` was not repeated here, so the count of the previous entry without GROMACS (8) is not re-measured.
- **What this does and does not show.** It shows that the one control written to catch an unparameterized metal ion is satisfied by the gate. It does not show that every unparameterized metal is refused: DD-456 records open gaps (a two-letter ion named `ZN2` or `CAL` without an element column, and a missing element column in general), and the control exercises one ion. NEG-011 (membrane protein or nucleic-acid complex) is still not implemented, so the registry holds 11 entries and the runner evaluates 10. Every NEG entry in `validation/corpus.yaml` stays `candidate`.
- **Supersedes, for the current tree only.** The statements "NEG-006 still fails" in `EV-BENCH-278` and in the `validation/corpus.yaml` header describe `27c39e1`; they remain true of that tree.
- **Where.** The runner regenerates its per-case reports (`--output-dir`); none were kept.
- **Related:** DD-201, DD-202, DD-456, `EV-BENCH-275`, `EV-BENCH-278`.

## EV-BENCH-283: the one arm-system that still failed at 3600 s in the ACPYPE supplement (`208_9CY2_JD5` Arm 1) parameterises in 1439 s when run alone starting from a near-idle host; the recorded failure was load-confounded; separately labelled, it does not replace the recorded result

- **Why this exists.** `EV-BENCH-281` reports 48 of 49 re-run arm-systems parameterising and one, `208_9CY2_JD5_arm1`, timing out again at 3600.3 s (load average 23.0 at start, 25.2 at end). Its Arm 3 counterpart finished at 3501.6 s under load 21.8 to 24.0, just inside the same limit. The frozen rule (`VAL_G_TIMEOUT_RERUN_FREEZE.md` section 5) says such an arm-system is reported as a genuine ACPYPE failure of that ligand and is not retried. That rule stands for the supplement. This entry is a separate, post hoc check of whether the failure was the ligand or the load; it was not part of the frozen design and replaces nothing.
- **Method.** The unchanged `run_one` of `validation/rerun_val_g_param_timeouts.py` (hence the unchanged `AcpypeDispatcher`, `acpype -c bcc -a gaff2 -n -4 -o gmx -d`, the recorded net charge, a copy of the stored arm SDF, source SHA-256 recorded in the result) called for this single arm-system, one worker, 3600 s timeout, into a new directory so no recorded result file was read or written. Tree: the run used branch `worktree-fix-dd455-synthetic-names` at `cb08fd3`, whose `src/` and `validation/` are identical to `origin/main` `f6487cd` (`git diff cb08fd3 f6487cd -- src validation` is empty). Result: `D:/Research_works/Dock2MD/validation_g/jd5_quiet_host_check_2026-10-31/results/208_9CY2_JD5_arm1.json`.
- **Result.** `tier1_valid` true, not timed out, return code 0, **1439.2 s**; audit: return code zero, files exist, no tleap errors, sqm converged, atom count matches, charge balance ok. Load average 0.39 at start and 13.38 at the end of the job (about 8 at the 18-minute mark; CI for another pull request overlapped and ACPYPE's own threads contribute). It was therefore **not a quiet host throughout**, only a far lighter one than the 23 to 25 of the recorded run.
- **Reading.** The ligand is parameterisable by ACPYPE in 24 minutes under moderate load, about 40% of the 3600 s limit. The recorded failure at 3600.3 s under load 23 to 25 was load-confounded, not a property of the ligand. One run, load not controlled, so the elapsed time is indicative only.
- **Effect if it were counted (sensitivity, not applied to any stored analysis).** For this arm-system the stored Tier-2 values are `v1` true and `v0`, `v2a`, `v2b` false (formal-charge disagreement with the neutral CCD reference). So only variant V1 changes: Arm 1 104 to 105, and the Arm 2-only : Arm 1-only discordances for Arm 2 against Arm 1 go from 3 : 0 (exact p = 0.25) to 2 : 0 (exact p = 0.5). V0, V2a and V2b, and the headline contrast (56 : 0, p < 1e-6), are unchanged. The Arm 3 counterpart is not re-run, and no other arm is affected.
- **How to quote.** The supplement's own result stands as recorded: 48 of 49 parameterise, one timed out at 3600 s. Where the paper needs the reason, say the one remaining failure was load-confounded and parameterised in 1439 s when re-run alone, citing this entry; do not edit `EV-BENCH-281`'s counts.
- **Related:** DD-453, `EV-BENCH-281`.

## EV-BENCH-284: manuscript number-trace pass at `3d77cf4`: 135 recomputed checks agree with the recorded numbers; two statements in EV-BENCH-220 are corrected (release window, manifest hash); the five stored `validate-docking` reports are recorded descriptively

- **Date:** 2026-11-01. **Kind:** a read-only recomputation, not a new run. No source, data, manifest or freeze document was edited. Tree measured: `origin/main` `3d77cf4d4020cdec3d03967e3d9471cc19664d27`.
- **Why this exists.** The manuscript's grounding documents repeat many numbers from this ledger. Each was recomputed from the raw report files with `python -I` before it was allowed into prose. The script is in the private manuscript repository (`MUShakibbb/Dock2MD-manuscript`, `positioning/mapping/trace/recompute_numbers.py`, commit `2c05bb5`, with its results beside it); it takes this repository as a read-only argument.
- **Result, agreement.** 135 assertions pass over `validation_f_population_b_ev_bench_222.json`, `validation_f_discrepancy_registry_rerun_dd242.json`, `val_f_population_c_report.json`, `val_g_stage3_rerun_208_report.json`, `val_g_oracle_rescore_dd446.json`, `val_g_template_comparator_report.json`, `val_g_param_timeout_rerun_dd453.json`, `validation/replicas_2026_11/results.json`, `validation/corpus.yaml` and the stored `validate-docking` reports. No recorded number checked in `EV-BENCH-222`, `-228`, `-230`, `-231`, `-276`, `-277`, `-279` or `-281` disagreed with its raw file. The Population B refused/crashed split (5/3) is not a field of the JSON (seven of the eight non-builds carry `other_error`); it rests on this ledger's correction text.
- **Result, corrections to `EV-BENCH-220`.**
  - **Release window.** The evidence list says the cohort was screened from deposits "2020-2026". The frozen manifest records the window `2023-01-01T00:00:00Z` to `2025-12-31T23:59:59Z` (`validation_f_population_b_manifest.yaml` lines 5-6; `BENCHMARK_DESIGN.md`, "Immutable Temporal Window"). Quote the manifest.
  - **Manifest hash.** `EV-BENCH-220` quotes SHA-256 `632f7a0dc1b4c73ba7e6db2f2fdf401826ea1eb5e9fbbe067c29cbfebe2054ff`. `sha256sum` of the file at `3d77cf4` gives `72713b65ca40f057e1e6a97973efcd0c5e40337429b3a044121378e15dd7f238`. The earlier value does not match the file; the file was not edited.
- **Result, derived and post hoc: composition of the Validation G 103-versus-49 gap.** From `val_g_oracle_rescore_dd446.json`: of the 54 systems valid for Arm 2 and not for Arm 1 under the executed oracle, 51 are formal-charge-only (Arm 1 passes tier 2 once formal charge is set aside, V1), 2 are bond-order errors and 1 is a tier-1 (ACPYPE) failure.
- **Result, `validate-docking` reports (descriptive; corpus-building runs, not a pre-specified study).** Five stored reports for four corpus systems, all Vina, `experiments/VAL-*/val*_redocking/validation_report.json`. Top-scored RMSD / lowest RMSD among the returned poses (A), status: VAL-003 0.38 / 0.38 PASS (excellent); VAL-004 at exhaustiveness 8 2.09 / 1.09 (pose 8) FAIL (poor); VAL-004 at exhaustiveness 32 2.20 / 2.20 FAIL (poor); VAL-005 0.42 / 0.42 PASS (excellent); VAL-006 3.90 / 1.25 (pose 3) FAIL (poor). In two reports (VAL-004 at exhaustiveness 8, VAL-006) the lowest-RMSD pose is under the 2.0 A criterion while the top-scored pose is not, the case the top-scored-only grading of DD-097 exists to expose. The RMSD uses the first valid atom mapping and is not minimised over symmetry-equivalent mappings (DD-097 caveat). No report was found for the other validated corpus systems.
- **Not shown.** That any of these reports predicts MD outcome or docking success on other systems; a pass rate for `validate-docking`; symmetry-corrected RMSD; any engine other than Vina.
- **How to quote.** Quote the raw files, not the earlier text, for the Population B window and manifest hash. Label the 51/2/1 split "post hoc, derived" and the redocking table "descriptive, four systems".
- **Related:** `EV-BENCH-220`, `-222`, `-277`, `EV-VALID-001` to `-006`, DD-097, DD-113.
- **Amendment 2026-11-01 (scope of the RMSD statement).** The sentence above that the RMSD "is not minimised over symmetry-equivalent mappings (DD-097 caveat)" describes the five stored reports only: they predate DD-214 and carry neither `raw_rmsd` nor `rmsd_basis`. Current `validate-docking` (`redocking_validation.py`, DD-214 IMPLEMENTED; `test_symmetric_ligand_automorphism_governs_verdict` and the rest of `tests/unit/test_redocking_validation.py` and `test_symmetry_rmsd.py` pass at `e1d4090` plus the docstring fix) minimises the heavy-atom RMSD over graph automorphisms with spyrmsd and records the uncorrected value as `raw_rmsd`. The five stored values were not recomputed; whether any of the three FAIL verdicts changes under the corrected RMSD is not shown. Quote them as "index-paired RMSD, written before DD-214".

## EV-BENCH-285: real Glide and GOLD output read through the parsers: a 2.57 GB Glide chunk parses without failures, forward reads are cheap and rewinds are not; a GOLD 5.3.0 folder keeps stereochemistry and builds on both chemistry paths

- **Date:** 2026-11-02. **Kind:** read-only parse and build runs on two files the maintainer supplied; no source or data file was edited. Source: trees whose parsers and `build` code equal `origin/main` `ffad760` (the Glide probes ran on the branch that became #493, the GOLD runs on `ffad760` plus a docs-only commit). RDKit 2025.09.5, Linux/WSL2 on one workstation. Inputs were read in place on the D: drive; no copy of the Glide file was made, temp files went to D:, and only GOLD solution 1 and the receptor were copied (to D:) for the native-path run.
- **Glide input.** `PC1_chunk_00004_htvs_pv.maegz`, 499,853,575 bytes compressed (gzip trailer 2,565,312,839 bytes uncompressed), last modified 2026-07-08 on the maintainer's drive. Result: 490,243 entries scanned, **468,110 compound identities** (the `(title, atom count, chemistry signature)` rule of the Glide parser), **0 scan failures**, 1 to 4 poses per compound (median 1; one compound has 4), scores from -9.375 to 6.803 with source `glide_maegz`. Every pose parsed (5 tested, 15 heavy atoms each) carried native chemistry. Discovery took 226 s (first run) and 354 s (second run); both runs overlapped CI jobs on the same machine and the load was not recorded; the score scan took 2.5 s.
- **Agreement with earlier records.** This is the file `EV-ADAPT-016` inspected (same name and size class; 490,243 ligand-pose blocks, which equals the count measured here). `EV-LIMIT-038` recorded discovery as extrapolated from a 10% slice (about 129 s) and cross-checked by one direct full-file run of 138.1 s; the 226 s and 354 s measured here are 1.6 to 2.6 times that, under CI contention on the same machine, so they neither confirm nor contradict an idle-machine figure. The 468,110 identities here count the parser's `(title, atom count, chemistry signature)` groups; `EV-ADAPT-016` counted 435,263 distinct titles among 490,204 title-bearing blocks, and the identity count is expected to be larger because one title can split into several signatures.
- **Glide access cost (measured, not modelled).** Parsing one pose by block index: block 167,039 took 26.0 s; block 199,908 straight afterwards took 6.2 s (about 5,300 blocks per second going forward); block 490,243 took 59.7 s; block 247,540 after that took 73.6 s, i.e. a jump backwards re-reads the stream from the start, as the parser's `gzip` design implies. These timings were taken while CI jobs ran on the same machine, so read them as order of magnitude. Working through units in file order (the order `discover_glide_entries` returns) therefore costs one pass; random access costs a pass per pose.
- **GOLD input and what it is.** Folder `Plasma_Project/Final 2k ligands`, for the PubChem conformer of CID 16398710 (one stereocentre, `[C@@H]`, S) against receptor 1D3H. Confirmed GOLD output from the files themselves: each solution carries `Gold.Version 5.3.0`, `Gold.Id.Protein 1D3H|1D3H_protein|mol2`, `Gold.PLP.Fitness` and the `Gold.PLP.*` parts; `bestranking.lst` and the `.rnk` file are GOLD-format; the fitness of solutions 1 to 3 (78.83, 75.32, 75.30) equals the `.rnk` rows. **The folder holds two overlapping runs:** solution files 4 to 10 were written 2026-07-20 22:33:42 to 22:33:52 and files 1 to 3, the `.rnk` and `bestranking.lst` at 22:34:48 to 22:34:51, and the rank files list only three solutions. Files 4 to 10 have fitness 73.94 to 92.69 and appear in no rank file. The folder also contains files from a Vina workflow (`config.txt`, `QVINA_*`), which are not GOLD output.
- **GOLD result.** (a) `scan_gold_scores` read all 10 files with no failures and ranked them by `Gold.PLP.Fitness`, highest first (pose 1 = 92.69, solution file 10), independent of file numbering. (b) All 10 poses have the same isomeric SMILES as the docked input, with the centre S in each; each carries parity `2` on that one centre. (c) `build --engine gold --mode md` on solution 1 succeeded on **two paths**: with the co-located input SDF resolved automatically as the reference (`ligand_source=ligand_colocated`, connectivity match of 35 heavy atoms, 67 ligand atoms) and, from a folder holding only the pose and the receptor, on the native-chemistry path (no mapper, MMFF hydrogens, 67 ligand atoms). The two complexes have identical heavy-atom coordinates (35 atoms, maximum nearest-atom deviation 0.0 A).
- **Not shown.** Any Glide-to-PLIP or Glide-to-MD run (no receptor was supplied with the Glide chunk); whether the 468,110 identities are 468,110 distinct molecules; chemistry correctness of any Glide pose against a reference; the throughput of `interactions` or `screen` over the whole container; that GOLD never alters stereochemistry (one ligand, one centre, none observed); whether GOLD's parity field is copied from the input or derived from the coordinates; multi-compound GOLD runs; PLIP on a GOLD complex.
- **How to quote.** "A 2.57 GB Glide chunk of 490,243 poses was scanned by the Glide parser without failures; reading in file order is a single pass, jumping backwards re-reads the stream (EV-BENCH-285)." For GOLD: "one real GOLD 5.3.0 ligand (10 solutions from two runs) kept its stereochemistry and built on both chemistry paths".
- **Related:** DN-042, EV-ADAPT-022, EV-ADAPT-016 to -021, DD-096.

## EV-BENCH-286: the ten implemented negative controls re-run on `main` `b227e00`: 10 of 10 refuse correctly with GROMACS on `PATH`

- **Date:** 2026-11-02. **Kind:** a re-run of an existing probe set; no source, corpus or control was edited. Tree measured: `origin/main` `b227e00` in a clean detached checkout. Command: `python -m validation.negative.runner --output-dir <dir>` with the project's `dock2md-ci` conda environment first on `PATH` and `/usr/local/gromacs/bin` appended (GROMACS 2026.3, mixed precision, CPU only), one workstation, one run. Per-control JSON reports and `aggregate.json` are in `D:\Research_works\Dock2MD\Claude\negative_controls_b227e00_2026-11-02\`.
- **Why.** `EV-BENCH-282` measured 10 of 10 at `a8c2fd8`; since then `src/` changed in 13 files (+199 / -48 lines: the typed refusal for a missing reference file, the ligand name in refusal messages, the `DOCK2MD_OUTCOME` marker, comment and help-text corrections, and the mapper and parser changes of DD-460 that landed after `a8c2fd8`). The number that describes the release candidate is this one.
- **Result.** NEG-001 to NEG-010 each reported `pass`: "10 of 10 refused correctly". NEG-006 (the unsupported-metal control) refuses, as at `a8c2fd8`. NEG-005 (the selenomethionine control, whose refusal belongs to `pdb2gmx`) was observed because GROMACS was on `PATH`.
- **Not shown, unchanged from `EV-BENCH-282`.** The probes call Python entry points, not the command line; in eight of ten any exception counts as a refusal, two require a specific error type and two check message content, so they show failure at the intended point, not a typed actionable refusal in every case; one ion is exercised; `ZN2`/`CAL`-type gaps remain open; NEG-011 (membrane or nucleic-acid complex) has no implementation; every NEG entry is still `candidate` in `corpus.yaml`. The count without GROMACS was not re-measured. If the release tag differs from `b227e00` in `src/` beyond the version string, re-run.
- **How to quote.** "All ten implemented malformed-input controls refused correctly (Dock2MD `b227e00`, GROMACS 2026.3 on the search path; EV-BENCH-286)." Never "every invalid input is refused".
- **Related:** `EV-BENCH-278`, `EV-BENCH-282`, DD-430 to DD-435, DD-456, DN-044.

## EV-BENCH-287: Validation F Populations B and C re-run on the release source: Population C 453 built / 17 refused / 2 crashed (452 builds byte-identical to the frozen pass); Population B P-xtal/F0 581 / 16 / 3 (recorded 592 / 5 / 3); P-tmpl unchanged; the recorded results stay the results of record

- **Date:** 2026-11-02. **Kind:** labelled re-run of three existing instruments on later code; nothing was edited, and no recorded report, checkpoint or output was overwritten. Tree measured: the `src/` of `origin/main` `674930c` (`git diff origin/main -- src` empty in the worktree at `8b6b5ab`), `dock2md 0.4.0`, run with that worktree's `src` first on `PYTHONPATH` (`dock2md.__file__` checked), env `dock2md-ci`, GROMACS 2026.3 and Open Babel on `PATH`, one workstation. The release version bump changes only the version string.
- **Why.** `EV-BENCH-279` ran on `27c39e1` and `EV-BENCH-222` on `e28a50b`; `src/` has changed since (14 files for Population C: DD-454, DD-456, DD-460, the typed refusals of #480/#481, the `DOCK2MD_OUTCOME` marker; DD-375's hydrogen gate and the #187 receptor-element gate for Population B). Owner item S2 asked whether the recorded numbers still describe the code that will be tagged.
- **Status of these results.** Population C was a single frozen pass (`docs/validation/VAL_F_POPULATION_C_FREEZE.md` §4: "No retry, repair or replacement"; findings "not fixed and re-run within this cohort"). **The re-run does not replace it:** `EV-BENCH-279` stays the result of record and this entry is a separately labelled check of later code, a deviation from the freeze that is recorded here. Population B has no such freeze rule; its release-code counts may stand beside the recorded ones. Opus (read-only review) recommended this split; the headline wording is an owner decision.
- **Population C (472 deposits, same manifest, sha256 `6fe14ac3...`, 8 workers, 900 s, same driver `validation/run_population_c.py`, new output directory).** Driver labels 453 / 19 / 0; with the freeze's definition (an input fault is a crash) the two receptor-parse failures (13CH_DGD, 9Z69_DGD) are crashes, giving **453 built / 17 refused / 2 crashed** against the recorded 453 / 16 / 3.
  - **452 of the 453 successful builds are byte-identical** (SHA-256 of the complex PDB) to the frozen pass; none differs.
  - Three systems changed, exactly as DD-460's resolution predicted: `9ZUZ_A1C32` crashed to success (DD-454/455/460), and its Open Babel InChI stereo layers equal the CCD's (`/t17-,18+,21-,22-/m1`, verdict `match`); `10YS_A1DCD` success to refused (the deposit ligand's own bond table has a collapsed cyclobutane; a pose/reference mismatch refusal, DD-460 "stated as deliberate"); `9WY9_F3S` DD-040 metal refusal to a pose/reference mismatch refusal (DD-461).
  - Unchanged: the 6 stereo-inversion refusals and the 1 ambiguity refusal, the 5 hydrogen-placement refusals, 3 of the 4 metal refusals' reasons. Refused 17 = 6 stereo + 1 ambiguity + 3 DD-040 metal + 5 hydrogen placement + 2 pose/reference mismatch.
  - The InChI check was run for the one new build only; for the 452 byte-identical builds it would give the recorded verdicts by construction. The full 472-system InChI pass was started, found slow on CCD downloads, and stopped; no number is quoted from it.
- **Population B P-xtal/F0 (600 cases, `validation/rerun_population_b_f0_cli.py` unchanged, run in six shards of symlinked case directories).** **581 built / 16 refused / 3 crashed** against the recorded 592 / 5 / 3 (`EV-BENCH-222`).
  - 11 builds recorded at `e28a50b` are now refused: **10 by the hydrogen-placement gate** ("hydrogen(s) are misplaced", DD-375, added 2026-10-16, after the recorded run): 8AVT_G3P, 8CLU_V0F, 8CN0_COA, 8ECC_VWX, 8G9E_YUT, 8OXG_W5N, 9C3Y_A1AUB, 9CV8_A1AZ7, 9K3O_E1U, 9VGK_VB4; and **1 by the receptor element check** (8GCY_Z3N: the extracted receptor carries element `X`, gate #187).
  - The recorded 5 refusals persist (7XRU_2CF and 9DP5_IHP as stereo inversion, 8RPO_A1H2C as ambiguity, 7Z8D_BCL and 8C87_BCL as DD-040 metal); the 3 crashes (8FC1_ERY, 8FC2_ZIT, 8FC4_ERY, receptor parse) persist. The script labels 13 of the 16 refusals `other_error`; the split above is from the messages.
  - **Not re-measured:** the stereochemistry result ("0 of 592 builds carries another stereoisomer than the CCD's") is tied to `e28a50b`; the independent output check was not re-run on the 581 outputs, nor were the 581 outputs compared with the recorded ones.
- **Population B P-tmpl/F0 (`validation/rerun_population_b_ptmpl.py` unchanged, 8 workers).** **Identical to the record for all 600 systems:** 541 CFS, 56 CRASH, 3 SCE, no system changed status.
- **What this says about S19 (ligand hydrogens before DD-375).** The 10 refusals are the only measurement so far: at least 10 of 592 Population B builds recorded before the gate carried ligand hydrogens the current gate refuses. It is a lower bound with no denominator for wrong-face placements; it does not measure how many of the other 581 recorded outputs had wrong-face hydrogens, and a crude geometric check of the old reconstructed ligands written during this work was discarded as invalid (different artifact, different criterion).
- **Not shown.** That any figure of `EV-BENCH-222`/`279` was wrong at the time it was recorded; a Population C re-run on the final tag (only the version string should differ, `git diff 674930c <tag> -- src` tells); a re-check of the 581 Population B outputs; Population A or Validation G on later code.
- **Where.** `D:\Research_works\Dock2MD\validation_f_c\population_c_rerun_2026-11-02\` (checkpoint, 472 build directories, `popc_O_inchi_rerun_9ZUZ.json`), `D:\Research_works\Dock2MD\validation_f\population_b_rerun_f0_2026-11-02\` (six `out_N/rerun.json`), `D:\Research_works\Dock2MD\validation_f\population_b_rerun_ptmpl_2026-11-02\ptmpl_rerun.json`.
- **How to quote.** "On the release source, the same frozen Population C manifest gave 453 built, 17 refused and 2 crashed; 452 of the 453 builds were byte-identical to the frozen pass (EV-BENCH-287; the frozen pass, 453 / 16 / 3, remains the result of record, EV-BENCH-279)." For Population B: "On the release source 581 of 600 built, 16 were refused and 3 crashed; eleven builds recorded earlier are now refused, ten by the hydrogen-placement gate (EV-BENCH-287)."
- **Related:** `EV-BENCH-222`, `EV-BENCH-279`, `EV-BENCH-286`, DD-375, DD-454, DD-456, DD-460, DD-461, DD-450.

## EV-BENCH-288: the shipped worked example, `examples/protein-ligand-basic/amber`, run end to end on the 0.5.0 release commit `5d7c818`: exit 0 in about 21 minutes, four stages completed, the citation list names ACPYPE and not Meeko

- **Date:** 2026-11-02. **Kind:** one run of a shipped example on the release tree; nothing was edited. Tree measured: `origin/main` `5d7c818` (the merge of PR #499, version 0.5.0), checked out clean; `dock2md.__file__` is that checkout's `src`; `run_manifest.json` records `dock2md_version` 0.5.0 and GROMACS 2026.3. Command: `python -m dock2md md run <copy>/protein-ligand-basic/amber/project.yaml --threads 8` on a copy of the example folder, `PATH` = `dock2md-ci/bin`, `/usr/local/gromacs/bin`, system directories; one workstation, one run.
- **Result.** Exit 0; started 12:33:48 UTC, finished 12:55:11 UTC (21.4 min including the analysis). `md.ledger.csv` wall seconds: `em` 60.8, `nvt` 299.6, `npt` 323.6, `production` 582.4 (sum 1,266 s), all with exit code 0. The run directory is 64 MB. `CITATION.txt` names ACPYPE (2 mentions) and no Meeko (0), as the example's README says it should. `PROVENANCE.md` and `analysis/report.md` were written.
- **Not shown.** That the run is reproducible bit for bit (GROMACS mixed precision, 8 threads, not re-run); that the analysis values equal the 2026-11-01 run recorded in the example README and `OPEN_ISSUES.md` (not compared); any scientific content of the trajectory (a smoke-scale demonstration). The serial CI runner was running the merge commits' test suites during part of the run, so the wall times are not those of an idle host.
- **Where.** `D:\Research_works\Dock2MD\Claude\worked_example_release_2026-11-02\` (`tree_sha.txt`, `started.txt`, `finished.txt`, `run.log`, the run directory).
- **How to quote.** "The shipped example ran end to end on the 0.5.0 release commit (21 min on one workstation; EV-BENCH-288)."
- **Related:** `EV-BENCH-287`, `EV-BENCH-286`.

## EV-BENCH-289: failure-injection comparison on seven single faults injected into the real 3HTB/JZ4 complex: a scripted no-checks baseline completed silently on 3 of 7, Dock2MD on 0 of 7 (it refused 7 of 7)

- **Date:** 2026-11-07. **Kind:** one pre-specified comparison, descriptive; PR #519. Protocol `9a0e9c6d` (2026-11-07 20:04:23 +06) and scripts `609904ef` (20:06:09) were committed before the first run (20:06:38). One baseline script repair (`6327defb`, a script defect; the pre-repair log is kept). Dock2MD arm: `dock2md` of the `dock2md` conda env with the agent worktree's `src` first on `PYTHONPATH`; `git diff --stat 8d9a1b07 HEAD -- src` was empty at the time of the run. Baseline arm: Lemkul's Protein-Ligand Complex tutorial as a script, acpype GAFF2/bcc for the ligand, amber14sb/TIP3P.
- **Result (7 comparable cases).** Silent success (exit 0, pipeline reached energy minimisation, no pre-listed key phrase): baseline 3 of 7 (missing bond orders NEG-001, chain gap NEG-003, covalent ligand NEG-004; exact 95% interval 0.10 to 0.82); Dock2MD 0 of 7 (0 to 0.41). Dock2MD refused 7 of 7, naming the fault in 5 (NEG-001 and NEG-007 did not name it). The baseline refused with the fault named in 2 (MSE, Mo) and crashed in 2 (truncated or empty pose). The fault-free control reached the end point in both arms.
- **Not shown.** A fault rate in real workflows (faults were injected, obvious and single, on one complex); anything about GROMACS-only workflows beyond this one baseline; independence of the arms (one author wrote both). NEG-003: `pdb2gmx` printed a `Long Bond` line that was not on the pre-listed key phrases, so it stays a silent success by the pre-specified rule; a reader may call it a warned success. The NEG-008 key-phrase list did not match its probe's message; reported, not edited. NEG-002, 009, 010 and 011 were excluded as non-comparable. The NEG-001 refusal message has since been improved (#522) and so describes code before that change.
- **Where.** `docs/validation/E4_FAILURE_INJECTION_PROTOCOL_2026-11-07.md`, `docs/validation/E4_FAILURE_INJECTION_RESULTS_2026-11-07.{md,json}`, `validation/failure_injection/`; raw logs `D:\Research_works\Dock2MD\Claude\e4_failure_injection_2026-11-07\runs\`.
- **How to quote.** "In a pre-specified comparison on seven injected single faults, a scripted tutorial workflow without checks completed silently on three and Dock2MD on none; Dock2MD refused all seven (EV-BENCH-289). Descriptive; one complex; not a fault-rate estimate."
- **Related:** `EV-BENCH-282`, `EV-BENCH-286`.

## EV-BENCH-290: redocking re-measurement of `validate-docking` on the corpus: arm A 5 of 7 pairs, arm B 3 of 7 (6 of 8 and 4 of 8 with VAL-011, a declared deviation); VAL-012 refused in both arms; chemistry control 9 of 9

- **Date:** 2026-11-07. **Kind:** one re-measurement with a protocol committed before the first docking output (`7bd42381`, amended twice after refusals by `dde77eb3` and `ad23cebe`, both part of the record); PR #521. Tree measured: `origin/main` `225c1409`, `dock2md` 0.5.0 invoked as `python -m dock2md validate-docking`, AutoDock Vina 1.2.5, exhaustiveness 8, 9 modes, seeds 101, 202, 303, 404, 505, `--cpu 8`.
- **Result.** Arm A is the tool's default (the crystal ligand's own conformer, box from its coordinates); arm B rebuilds the ligand from the CCD SMILES with torsions randomised and displaces it. Per-system verdict: majority of the 5 seeds with top-scored, symmetry-corrected, heavy-atom RMSD below 2.0 A. On the protocol's denominator (VAL-015 duplicates VAL-002; VAL-012 refused; VAL-011 a candidate outside it) arm A passes 5 of 7 (Wilson 95% 0.36 to 0.92) and arm B 3 of 7 (0.16 to 0.75). Adding VAL-011, which the protocol did not pre-specify, gives 6 of 8 and 4 of 8. The all-seeds rule: arm A 5 of 7, arm B 1 of 7. The independent RDKit no-fit symmetry-aware RMSD agrees with the reported value on all 90 successful runs (largest difference 0.0000 A). Displaced-box control: VAL-002 fails on 3 of 3 seeds (about 8.6 A).
- **VAL-012 (rapamycin).** Refused in both arms at pose reconstruction. Checked by hand (Meeko 0.7.1 default, Vina 1.2.5, seed 101, pose 1 only): Meeko opens the macrocycle (glue atoms `G0`, `CG0`); the two closure carbons are 1.51 A apart in the prepared ligand and 24.81 A in the docked pose, so the refusal is correct.
- **Chemistry control.** The ligand extracted from the complex has a standard InChI identical to the wwPDB ideal SDF for all 9 systems that ran.
- **Default `--complex` path.** 8 of 14 runs refused: four on alternate locations (VAL-002, 010, 012, 015; fixed by #520, issue #518), VAL-004 (FOL excluded as a BioLiP crystallisation artifact), VAL-013 (NAP and STR ambiguous).
- **Not shown.** A success rate (N of 7 cannot separate arms or rank settings); the pre-specified 1.0 A band (not computed); a larger-box arm; an external set (Astex, PoseBusters). The study was stopped by its agent at a cost limit and finished by the orchestrator. The pre-DD-214 reports of `EV-BENCH-284` stay as recorded; the VAL-004 difference from them is not a before-and-after of the docking (metric and seed policy differ).
- **Where.** `docs/validation/REDOCKING_RERUN_PROTOCOL_2026-11-07.md`, `docs/validation/REDOCKING_RERUN_RESULTS_2026-11-07.md` (the deviation note is in it); heavy outputs `D:\Research_works\Dock2MD\Claude\redocking_rerun_2026-11-07\`.
- **How to quote.** "In a seeded, symmetry-corrected redocking re-measurement, the default self-docking passed 5 of 7 systems and a rebuilt, displaced ligand 3 of 7 (EV-BENCH-290); descriptive, N of 7, not a success-rate estimate."
- **Related:** `EV-BENCH-284`, `EV-BENCH-289`, DD-214.

### Addendum to EV-BENCH-290 (2026-11-09): one count corrected, an RMSD cross-check added

Append-only: the entry above is unchanged. Measured from the stored runs of the 2026-11-07 re-measurement, which were not re-docked; the checking scripts are in the Dock2MD-manuscript repository (private, outside this repository) and their outputs are not part of this tree.

- **Correction.** The entry says "Default `--complex` path. 8 of 14 runs refused". The raw records (`runs.jsonl`, `summary.json`) hold **10** default-path runs, one per system, of which **6** refused (alternate locations: VAL-002, 010, 012, 015; ligand detection: VAL-004, VAL-013) and 4 succeeded (VAL-003, 005, 006, 011). The six causes the entry lists are those six. "8 of 14" most likely adds four repeated runs: `runs_armA.jsonl` holds four extra `default_path` records (R1 VAL-002 refused, R2 VAL-003 succeeded, R3 VAL-004 refused, R4 VAL-005 succeeded, seed 101) from an aborted first driver (`drive_armA.log`) whose directories `drive_p1.log` later overwrote, and 10 + 4 = 14 runs and 6 + 2 = 8 refusals match exactly. That the aborted driver is the origin of the text is an inference; the arithmetic is exact. The same sentence stands in `docs/validation/REDOCKING_RERUN_RESULTS_2026-11-07.md` (it carries a dated correction below it). No other number in the entry depends on 14 or 8. The post-fix re-check (`issue518_check`, #520) covers VAL-002, 010 and 015; VAL-012 was not re-run.
- **Independent RMSD cross-check, repeated.** Every succeeded run of `runs.csv` (45 arm A and 45 arm B, 90) was re-scored from its stored top-scored pose against the crystal ligand of its system with RDKit `rdMolAlign.CalcRMS` (symmetry-aware, no superposition, heavy atoms): largest difference from the reported top-1 RMSD 1.8e-15 A, 0 runs over the 0.01 A criterion fixed before the run, 0 changes of the 2.0 A verdict. The `independent_rmsd_check` block of `summary.json` records 24 poses over 12 systems; the 90 above come from this re-run. A second run with spyrmsd 0.9.0 agreed exactly but the package computes RMSD with spyrmsd (`src/dock2md/symmetry_rmsd.py`), so it reproduces the package and is not an independent check. The check covers the RMSD arithmetic on the stored poses, not the docking, the box or the choice of the top-scored pose.
- **Headline counts recomputed** from `summary.json` and `runs.jsonl` (19 checks, 0 fail): arm A 5 of 7 and arm B 3 of 7 on the protocol denominator; 6 of 8 and 4 of 8 with VAL-011; all-seeds rule 5 of 7 and 1 of 7; Wilson intervals 0.36 to 0.92 and 0.16 to 0.75; displaced-box control 3 of 3 seeds failed (8.64 to 8.67 A); chemistry control 10 of 10 entries match in `summary.json` (9 of 9 excluding the refused VAL-012, as the entry says).
- **Related:** DD-470 (a macrocycle warning at ligand preparation, issue #523).

## EV-BENCH-291: independent stereo check of the DD-242 gate: three standalone routes flag 18, 17 and 17 of the 18 genuine stereoisomer cases; among 578 completed cases the InChI routes flag 1 (an allene) and RDKit 4 (3 phosphorus-only, 1 protonated amine)

- **Date:** 2026-11-08. **Kind:** a pre-specified concordance study (protocol committed at `8d1a9c93` before any real run, Amendment 0 before any real run, Amendment 1 after run 1; run 2 is the result of record, run 1 is kept); draft PR #526 (`t4-t5-independent-stereo-check`). The evidence files named below are on that branch until it is merged.
- **Claim.** On the 138 registry cases (EV-BENCH-228) and the 472 Population C deposits (EV-BENCH-279), three standalone routes read the stereochemistry of the ligand coordinates against the declared chemistry (the CCD ideal SDF): R1 RDKit (stereo perceived from 3D, new CIP labeler), R2 the PoseBusters 0.6.5 `identity` module with the options of its `redock` configuration, R3 Open Babel 3.1.0 standard InChI from a 3D heavy-atom SDF. On the 18 cases the gate refuses as stereoisomers (12 registry: 7 tetrahedral, 4 E/Z, 1 ambiguous; 6 Population C) R1 flags 18 of 18, R2 17 of 18 and R3 17 of 18 (exact 95% intervals 0.815 to 1.000 and 0.727 to 0.999). The one case not flagged by R2 and R3, `8YP5_1FM`, is the one the gate refuses as ambiguous (a twisted double bond: RDKit reads a definite E-to-Z difference, the InChI of the placed ligand has no `/b` layer). The stored tag-based (pre-DD-242) outputs carry the same coordinates as the deposits, so the same 12 registry cases are flagged on the output the user would have received. The genuine set is defined by the gate's own refusals: this is concordance, not an error rate.
- **Cases the gate completed (578: 125 registry on the DD-242 rerun, 453 Population C).** R2 and R3 flag one each, the same system, `9VMC_A1ESS`, an **allene** whose axial configuration in the deposit differs from the CCD **ideal SDF** (dihedral -90.0 versus +109.3 degrees in all 12 placements) **but agrees with the CCD's own InChI descriptor** (`/t9-/m0/s1`, `A1ESS.cif` line 143; the ideal SDF is `/m1`). The ideal SDF is the opposite enantiomer of its entry, so this is a limit of the reference and not a wrong deposit or a missed inversion. RDKit and the gate do not read axial chirality (DD-242 limits), so the build succeeded in the frozen Population C pass. R1 flags 4 systems: 3 at phosphorus only (`8TYV_I8P`, `9IH0_A1I43`, `9T48_4WZ`; DD-217 invariant 4) and 1 protonated ring nitrogen (`8SWQ_DIH`; InChI treats it as non-stereogenic; the current gate refuses this case at the hydrogen-placement gate). R1 is `mapping_dependent` on 128 of 578 (post hoc: 124 of 129 deposit subjects differ only at phosphorus). Survey of the ideal files: 0 allenes in 1,031 parsed Population B files, 1 in 488 parsed Population C files (10 Population C SDFs did not parse).
- **Gated build on the tree measured (138 registry cases).** 117 completed, 21 typed refusals, 0 crashed: the same 12 stereo cases, 1 metal refusal (`7WG0_MNH`), 8 `CoordinateTransferError` from the hydrogen-placement gate (cases the DD-242 rerun had completed; DD-375 landed afterwards). On 570 gated outputs (117 plus the 453 frozen Population C builds) R2 reads 566 `same`, 3 `not_assessable`, 1 `stereo_differs`; R3 569 `same`, 1 `stereo_differs`; both flags are the allene system.
- **Instrument and tree.** Amendment 1 followed run 1, in which an aromatic N-H could not be kekulised and Open Babel returned `route_error` on 40 of 125 completed registry cases and 329 of 453 Population C successes (fixed, 11 controls pass); a sentence of Amendment 1 about PoseBusters was wrong and is corrected in the protocol. Dock2MD branch `8d1a9c93` for the gated build, `src/` identical to `origin/main` `e0d450da`; scripts at `1b405453` for run 2; RDKit 2026.03.6, PoseBusters 0.6.5, Open Babel 3.1.0 (the declared conda 3.1.1 build; not the 3.2.1 build of the Validation G comparator); 8 workers. `src/` has changed since (DD-470, DD-471 and log wording); the gate modules are unchanged by them.
- **Evidence.** `docs/validation/T4_INDEPENDENT_STEREO_CHECK_PROTOCOL_2026-11-08.md` and `..._RESULTS_2026-11-08.md`, summaries of both runs, `T4_GATED_BUILDS_2026-11-08.json`, `T4_POSTHOC_R1_MAPPING_DEPENDENT_2026-11-08.json`, controls output (all in `docs/validation/` on the PR branch); scripts in `validation/independent_stereo_check/`; raw `results.json` (sha256 `5defd532999e36d122f16706bc76b063e994a5f8e02605a539c5c483be4d2c5b`, run 2) on `D:/Research_works/Dock2MD/validation_f/t4_independent_stereo_2026-11-08_run2/`.
- **What it supports.** For the cases the gate refuses as inverted stereo, off-the-shelf tools reproduce the flag on the coordinates. A standalone InChI check also flags one axial-chirality difference between a deposit and its ideal SDF that the gate does not read; the deposit agrees with the CCD descriptor.
- **What it does not support.** A rate of error in the PDB or of any tool; independence of R1 from the earlier deposit check, of R1 and R2 from each other (both use RDKit perception from coordinates), or of R3 from the frozen output check on the frozen-pass outputs; any claim that the gate catches axial chirality, or that the ideal SDF is a reliable reference for axial stereo (here it contradicts the CCD descriptor). "6 of 6 stereoisomer deposits refused" holds for tetrahedral centres and E/Z only. Why PoseBusters could not generate an InChI for one of the molecules in 8 deposit subjects was not investigated.
- **How to quote.** "Three standalone routes (RDKit, the PoseBusters identity module, Open Babel InChI) flagged 18, 17 and 17 of the 18 cases the gate refuses as stereoisomers (EV-BENCH-291); a concordance check against the gate's own refusals, not an error rate; axial chirality is not checked by the gate."
- **Related:** EV-BENCH-228, EV-BENCH-279, DD-242, DD-375, DD-217.

## EV-BENCH-292: MD-side scope probe (preparation only): across 16 system runs of 11 real PDB entries, no input component was dropped without a statement and nothing crashed; 3 of 13 refusals stop on a scope feature itself

- **Date:** 2026-11-08. **Kind:** a pre-specified probe (protocol committed at `3d24fc94` before arm 1; Amendment 0 after an independent methods review, before any run; Amendment 1 at `f2e698a4` before arm 2, which is **post hoc**); draft PR #528 (`t8-md-scope-probe`). The evidence files named below are on that branch until it is merged.
- **Claim.** One real PDB entry per scope category (apo protein 1LYZ, heme enzyme 1A6M, two ligands with NADP 1RX2, phosphorylated residue 1ATP, selenomethionine 1MWR, glycoprotein 2BAT, nucleic-acid complex 1TUP, membrane protein 2RH1, covalent inhibitor 2J5F, iron-sulfur cluster 1FD2, metal-bound ligand with three copies 3HS4) was run unedited through `dock2md md init` and `md prepare` with the shipped template, no `mdrun`, no minimisation. **Arm 1 (pre-specified):** 1 ran with nothing absent (1LYZ), 10 typed refusals, 0 silent alterations, 0 crashes, 0 timeouts. **Arm 2 (post hoc):** the five complex systems that arm 1 stopped at ligand detection re-run with `input.complex.resname` set to the designated ligand: 2 ran after recorded alteration (1RX2: 153 waters, NAP and BME stripped; 2BAT: 116 waters and 15 glycan residues stripped, each with its own INFO line), 3 typed refusals (2J5F covalent link named; 3HS4 three ligand copies named; 2RH1 raw `pdb2gmx` text), 0 silent alterations. Of the 13 refusals, 10 carry a Dock2MD-written message and 3 (1TUP, 1FD2, 2RH1 arm 2) carry raw GROMACS text inside a typed error; only 1ATP (metal coordination) and 2J5F (covalent) refuse on a scope feature.
- **Where the probe stopped before the scope feature.** 1A6M: RDKit rejects the HEM CCD ideal SDF (explicit valence of an O atom), so a heme reference cannot be supplied that way; 1RX2: auto-detection chose NAP and the heavy-atom count mismatched the FOL reference; 1MWR: a gap check (7 gaps) fires before the selenomethionine residues; 2BAT, 2RH1, 2J5F, 3HS4: `LigandDetectionError` (several candidates, covalent exclusion, three copies); 1TUP and 1FD2: `gmx pdb2gmx` "Residue 'DT' / 'SF4' not found in residue topology database"; 2RH1 arm 2: `pdb2gmx` on an incomplete Asp side chain. Selenomethionine, phosphorylated residues, lipids and the membrane, DNA and clusters were therefore not shown to be refused or handled by a scope rule.
- **Observations.** (1) `md prepare` writes no run manifest; the recorded removals exist only in the console output. (2) The apo path keeps crystal waters (101 in 1LYZ) without a message, the complex path strips and logs them; the apo template says it expects a file with no waters. (3) The glycans stripped from 2BAT were attached to asparagine side chains and the INFO wording did not say so (reworded since, without a behaviour change).
- **Instrument and tree.** Selection: four entries by an RCSB full-text rule (first of the first 40 hits, release-date order, X-ray at 2.5 A or better, before 2020, class test on the mmCIF), seven named; entries checked and dropped are in the protocol. Arm 1 at Dock2MD `3d24fc94`, arm 2 at `f2e698a4`, `src/` identical to `origin/main` `e0d450da`, clean; GROMACS 2026.3, Python 3.12.13, RDKit 2026.03.6; cap 30 minutes per system (longest 115 s). On a repeat, 1TUP and 1FD2 would now be refused by name before `pdb2gmx` (DD-471); this entry's counts describe the earlier tree.
- **Evidence.** `docs/validation/T8_MD_SCOPE_PROBE_PROTOCOL_2026-11-08.md` and `..._RESULTS_2026-11-08.md`, the arm result files and `validation/md_scope_probe/` on the PR branch; raw logs and workspaces on `D:/Research_works/Dock2MD/validation_f/t8_md_scope_probe_2026-11-08/` and `..._arm2_2026-11-08/`.
- **What it supports.** On these eleven inputs, `md prepare` did not drop a component without a statement and did not crash; the messages Dock2MD writes name their cause.
- **What it does not support.** That MD scope is handled in general; any rate; the handling of selenomethionine, phosphorylated residues, lipids, DNA or iron-sulfur clusters (not reached); other silent changes that do not remove a named component (protonation, capping, rebuilt side chains) were not examined.
- **How to quote.** "Across 16 preparation runs of 11 real entries no input component was dropped without a statement and nothing crashed; 3 of 13 refusals stopped on a scope feature itself (EV-BENCH-292); a probe, not a rate."
- **Related:** DD-201, DD-210, DD-433, DD-471, DN-047; manuscript limitations register L20.

## EV-BENCH-293: pre-tag re-runs on the 0.5.0 release candidate: negative controls 11 of 11, independent stereo check and MD scope probe unchanged, Populations B and C unchanged; the only differences are the three the decision ledger already explains and an RDKit-version effect on `CONECT` records

- **Date:** 2026-11-09. **Kind:** re-runs of pre-specified studies on a new tree, each a labelled deviation from its frozen pass (the frozen results stay the results of record). No new protocol; the protocols of EV-BENCH-282/286 (T1), 288 (T3), 291 (T4), 292 (T8), 279/287 and 222 (T2) were reused unchanged.
- **Tree.** Dock2MD `925461ef` (`src/` identical to `origin/main` `cd69da5f`, and to `bc8a3bf2`, which differs only in ledger text), clean. 49 files, +2,031/-585 against `5d7c818` in `src/`. GROMACS 2026.3, Open Babel 3.1.0, PoseBusters 0.6.5. Two environments, both stated per result: the workstation env `dock2md` (Python 3.12.13, RDKit 2026.03.6) and the shipped env `dock2md-ci` (RDKit 2025.09.5, the version `environment.yml` and `locks/` pin and the one the frozen Population C passes used).
- **T1 negative controls.** 11 of 11 refused correctly (NEG-001..011, NEG-011 being the nucleic-acid half), in both environments.
- **T4 independent stereo check.** `run_gated_builds.py` then `run_t4.py` (instrument controls `test_independent_stereo_routes.py`: 11 passed first): 610 results, 0 worker errors; the `summary` section of `summary.json` is **identical** to the 2026-11-08 run 2 (12 genuine cases refused, 117 completed, 21 typed refusals; RDKit 12 of 12 genuine flagged, PoseBusters 11, Open Babel 11 on the 12 refused genuine cases of the registry stratum). Wall time 262 s (173 s then). Under RDKit 2025.09.5 the 138 gated builds have the same class, return code and outcome marker for every subject (117 completed, 21 typed refusals); 47 of the 117 built complexes differ byte for byte between the two RDKit versions in hydrogen coordinates only (atoms identical, heavy-atom coordinates identical, largest hydrogen shift 0.001 A). PoseBusters is not installed in the shipped env, so the three-route comparison was run in the workstation env only.
- **T3 worked example** (`examples/protein-ligand-basic/amber`, `md run`, workstation env): exit 0, six stages, `analysis/report.md` written, `CITATION.txt` lists ACPYPE 24.8 and not Meeko (S27 satisfied). **Deviation:** the MD stage took 7,822 s (125 min in total) against about 1,266 s (21 min) on 2026-11-02, because this run did not pass `--threads 8`: GROMACS used 14 OpenMP threads on a 14-core host also running other jobs, the earlier run used 8. The stage times are therefore not comparable; exit code, stages and citation list are.
- **T8 MD scope probe** (preparation only; arm 1 pre-specified, arm 2 post hoc as before): arm 1: 1LYZ ran, 10 typed refusals, **0 class changes** against 2026-11-08; the outcome line changed for 3 entries (1MWR, 1TUP, 1FD2) from `PreparationError` to the typed `UnsupportedResidueError`, as DD-471/474 intend. Arm 2: 1RX2 and 2BAT ran after recorded alteration, 2RH1, 2J5F and 3HS4 typed refusals, 0 changes. No input silently succeeded and nothing crashed.
- **T2 Populations B and C.** Population C (472 systems, manifest sha256 `6fe14ac3…`): **453 built, 19 refused, 0 crashed**, in both environments. Against the 2026-11-02 rerun (EV-BENCH-287): 0 outcome changes; under RDKit 2025.09.5 all 1,397 built `.pdb` files are byte-identical to it. Against the frozen production pass (EV-BENCH-279): 2 changes, both already explained (`9ZUZ_A1C32` crashed to success, DD-454/455/460; `10YS_A1DCD` success to refused, the deposit ligand's collapsed cyclobutane, DD-460). Under RDKit 2026.03.6 the outcomes are the same, but 492 of the 1,397 `.pdb` files differ from the 2026-11-02 files: 489 in `CONECT` records only (the alternate Kekule form of the same aromatic rings, which neighbour carries the repeated entry) and 3 in `ATOM`/`HETATM` lines, not examined further; the input extraction is deterministic within an environment and its output is byte-identical to the 2025.09.5 one, so the effect is the RDKit version. Population B (600 systems each): P-xtal/F0 581 OK, 16 other error, 2 `ChiralInversionError`, 1 `StereochemicalAmbiguityError`; P-tmpl/F0 541 CFS, 56 CRASH, 3 SCE; **0 outcome changes** in both arms and both environments against the 2026-11-02 reruns.
- **Slow tier (`-m slow`, workstation env, GROMACS 2026.3, single worker, fixtures symlinked from the canonical checkout).** First pass 2026-11-09 17:54 to 21:21 UTC (3 h 37 min): 98 passed, 10 skipped, **1 failed and 6 errors, all seven 300-second subprocess timeouts** (six errors in the shared `dd068_analysis_engine` fixture, whose `mdrun` energy-minimisation stage timed out; the failure `test_to_gromacs_topology_raises_on_atom_count_mismatch`, an ACPYPE call that timed out). Those seven tests, re-run alone on an idle machine with the same environment (21:22 to 21:29 UTC, load average 3), **all passed** (7 passed in 472 s). So across the two runs: 105 passed, 0 failed, 10 skipped, the 10 being tests that need CGenFF inputs or `cgenff_charmm2gmx.py` that are not on this machine (the 29 fixture skips of an unlinked worktree did not occur). **Cause of the timeouts: not established.** They match the failure mode recorded earlier (a 300-second per-stage timeout when the CPU is shared) and I was running read-only analysis scripts over the result files at the start of the run, when this fixture ran, but I did not measure the load then; the evidence is that they pass alone, not that contention was the cause.
- **Evidence.** Raw outputs, logs and the tree SHA record on `D:/Research_works/Dock2MD/Claude/prerelease_rerun_2026-11-09/`; drivers and comparison scripts in `validation/prerelease_rerun_2026_11_09/`.
- **What it supports.** On this tree the gates behave as they did on the trees behind EV-BENCH-279, 282/286, 287, 291 and 292, apart from the typed-error change in T8 (DD-471/474) and the explained Population C differences; the version of RDKit pinned in `environment.yml` and the one on the author's workstation give the same outcomes on these studies.
- **What it does not support.** Any new rate; stage wall times for T3; behaviour on another RDKit version, another platform or a GPU; the ten slow tests that need CGenFF inputs (skipped, not run).
- **How to quote.** "Re-running the negative controls (11 of 11), the independent stereo check, the MD scope probe and Validation F Populations B and C on the 0.5.0 release candidate changed no outcome except as already explained in the decision ledger (EV-BENCH-293)."
- **Related:** DD-460, DD-470 to DD-478, EV-BENCH-279, 282, 286, 287, 288, 291, 292, EV-BENCH-222.

### Addendum to EV-BENCH-293 (2026-11-10): `src/` changed after the re-runs, in one log message

After the re-runs above, one string in `src/dock2md/run_engine/coordinator.py` was changed: the run-level reliability warning now says that a compound with `broken_bond_pose` has a docked pose whose molecule is broken, instead of calling it "outside the domain where the engine is a reliable pose predictor" (DD-478 wording; found while testing the notebook). **Authority and class:** the owner's rule of 2026-11-10 (a change whose effect a reviewer would not question may touch the code without revalidation): this is a log message only. No flag, column, outcome, decision or output file changes; when no pose is broken the warning text is byte-for-byte what it was (a test pins it). **What was run:** the fast suite on the changed tree and the affected test files; T1, T2, T3, T4, T8 and the slow tier were **not** repeated, because no code path they exercise changed. EV-BENCH-293's statement that `src/` is byte-identical to the validated tree therefore holds for `cd69da5f` and for the 0.5.0 release commit only up to this one message string. Considered and **not** done under the same rule: the `doctor` footer wording ("N check(s) failed" for optional tools; DD-312 pins the default output as unchanged, and the next sentence already explains it) and a package check for a box that overlaps no receptor atom (already refused since DD-256).


## EV-BENCH-294: re-runs after DD-479, DD-480 and DD-481 (MOL2 reference stereo, unspecified-stereo warning, resume library identity): negative controls 11 of 11, independent stereo check, Populations B and C unchanged, worked example runs

- **Date:** 2026-11-11. **Kind:** re-runs of pre-specified studies on a new tree, each a labelled deviation from its frozen pass; the matrix of the 2026-11-10 fix plan (`chemistry.py` and parsers: T1, T2 Populations B and C, T4; `ligand_preparer.py`: T3) set which to run. Protocols of EV-BENCH-282/286 (T1), 288 (T3), 291 (T4), 287 and 222 (T2) reused unchanged. T8 not run: no MD-scope file changed.
- **Tree.** Dock2MD `b02ccd02` on `origin/main` `9fede317` (merge of #549, which follows #548); `git diff 9fede317 -- src` empty, so the tree measured has the `src/` of `9fede317`. The driver refuses to run unless `dock2md` imports from the worktree's `src`; the import path is recorded. Workstation environment only (`dock2md`, RDKit 2026.03.6, GROMACS 2026.3, Open Babel 3.1.0). **The shipped environment (`dock2md-ci`, RDKit 2025.09.5) was not run this time.**
- **What changed in `src/` since the tree of EV-BENCH-293 (`cd69da5f`, plus one log string at `21ad45a6`):** DD-479 (`chemistry.py`, `CoordinateTransfer.transfer()`: stereo perceived from the reference geometry of a MOL2 reference), DD-480 (`ligand_preparer.py`: one warning for unspecified stereocentres and double bonds), DD-481 (`resume.py`, `run_engine/coordinator.py`: a docking resume refuses a changed library), and the notebook/`coordinator.py` wording of #546/#547.
- **T1 negative controls.** 11 of 11 refused correctly (NEG-001..011), GROMACS on `PATH`.
- **T4 independent stereo check.** `run_gated_builds.py`: 138 builds, 117 completed, 21 typed refusals, 0 worker errors; `run_t4.py`: the `summary` section of `summary.json` is **identical** to the 2026-11-08 run 2.
- **T2 Population C** (472 systems, manifest sha256 `6fe14ac3…`): 453 built, 19 refused, 0 crashed. Against the 2026-11-02 rerun (EV-BENCH-287): **0 outcome changes**. Against the frozen pass (EV-BENCH-279): the same 2 changes as in EV-BENCH-293, both explained (`9ZUZ_A1C32`, `10YS_A1DCD`; DD-460).
- **T2 Population B** (600 systems per arm): P-xtal/F0 581 OK, 16 other error, 2 `ChiralInversionError`, 1 `StereochemicalAmbiguityError`; P-tmpl/F0 541 CFS, 56 CRASH, 3 SCE; **0 outcome changes** in both arms against the 2026-11-02 reruns.
- **T3 worked example** (`examples/protein-ligand-basic/amber`, `md run --threads 8`): exit 0, six stages, `analysis/report.md` written, `CITATION.txt` lists ACPYPE 24.8 and not Meeko. The MD stage took 2,318 s against about 1,266 s on 2026-11-02; another job on the host was using about six cores (load average 6.9 at the start), so stage times are not comparable. Exit code, stages and citation list are.
- **Not covered.** None of these studies is known to feed a MOL2 reference to `CoordinateTransfer`: `validation/corpus.yaml` has no `.mol2`, and whether T4 or Population builds use one was not established. So these runs show that the changes did not alter any outcome of the existing studies, **not** that the MOL2 fix works on a real system; that evidence is the unit test `test_dd479_mol2_reference_stereo.py` (a mirrored pose is refused) and nothing more. DD-481 was not exercised by a real resumed run. Not run: the slow tier, the shipped environment, T8.
- **Evidence.** Raw outputs, logs and `tree_sha.txt` on `D:/Research_works/Dock2MD/Claude/postfix_rerun_2026-11-11/`; the driver is `validation/postfix_rerun_2026_11_11/run_postfix.sh`. Comparisons used the read-only scripts of `validation/prerelease_rerun_2026_11_09/` with the output directory substituted.
- **What it supports.** On this tree the gates behave as they did on the trees behind EV-BENCH-279, 282/286, 287, 288 and 291, under the workstation environment.
- **What it does not support.** Any new rate; stage wall times for T3; behaviour under RDKit 2025.09.5, another platform or a GPU; any claim about MOL2 references beyond the unit test.
- **Related:** DD-479, DD-480, DD-481, EV-BENCH-293, EV-BENCH-287.

### Addendum to EV-BENCH-293 and EV-BENCH-294 (2026-11-11): Population C under the freeze rule is 453 built / 17 refused / 2 crashed, not 453 / 19 / 0

Found by the independent Call B review (Opus 5.5, B3-6) and confirmed against the result files. EV-BENCH-293 and EV-BENCH-294 quote "453 built, 19 refused, 0 crashed" for Population C. Those are the driver's labels (`validation/run_population_c.py`). The freeze (`VAL_F_POPULATION_C_FREEZE.md`) and Population B call an unreadable input a crash, and `EV-BENCH-287` already gave the corrected split for the same driver output: the two receptor-parse failures (`13CH_DGD`, `9Z69_DGD`, "Unable to parse receptor") are crashes, so **the freeze-rule split is 453 built / 17 refused / 2 crashed** (the 2026-11-11 result file labels both as `refused`, `other_typed_refusal`; checked). By the driver's reason labels, the 19 "refused" are 6 `ChiralInversionError`, 1 `StereochemicalAmbiguityError`, 4 `DD-040_metal` and 8 `other_typed_refusal`; removing the two parse failures leaves 6 in the last group. (The ledger's own grouping in `EV-BENCH-287`, which reads the messages, differs from these labels and was not redone.) Per system, the status and the driver's reason label of the 2026-11-11 run are identical to those of the 2026-11-09 run (472 of 472). The comparisons in both entries (0 outcome changes against the 2026-11-02 rerun; the same 2 changes against the frozen pass) compare per-system status and are not affected; only the tally wording is. Quote 453 / 17 / 2 where a refusal count and a crash count are reported separately (rule 8 of the repository's `CLAUDE.md`: a refusal is not a crash).

## EV-BENCH-295: Wrong-face ligand hydrogens in stored pre-DD-375 outputs: a fresh read-only run of the detector reproduces the 2026-11-07 audit (Population B P-xtal/F0 304 of 460, DEKOIS screen_out 1,664 of 4,201); none in P-tmpl, in the post-fix re-run (0 of 447) or in any MD ligand input; the "possible defect" of the audit (SDF against complex PDB, 7.37 A) is an artifact of its comparison

- **Date:** 2026-11-11. **Kind:** read-only re-run of an existing audit; nothing was rebuilt or edited, no `dock2md` code ran. Closes the W2 trace that `EV-BENCH-266` left open (it checked only the nine VAL-006 poses, by InChI).
- **Instrument.** The detector `hface.py` of the 2026-11-07 audit (RDKit and numpy only, never imports `dock2md`; scratch folder `/home/mushakibbb/dock2md-dd375-hface-audit-2026-11-07/`, not in the repository). For each sp3 centre with three heavy neighbours and one explicit hydrogen, `cos_h = unit(H - A) . unit(sum unit(Ni - A))`; about -1 is a correctly placed hydrogen, `cos_h > 0` is the wrong face. Its own validation (9 of 9 known VAL-006 poses flagged; rebuilds at `899c2ab` 9 of 9 flagged, at `a6ce0c9` with DD-375 0 of 9) was **not repeated** in this run. The same script and the same manifests were used, so this is a reproduction of the numbers, not an independent second detector.
- **Run.** Fresh run on 2026-11-11 over the manifests of the audit (`run_batch.py`, 6 workers, RDKit 2026.03.6, `PYTHONNOUSERSITE=1`), 5,634 items outside DEKOIS and the 8,795 `screen_out` items; 5 min 41 s. Outputs, manifests and logs: `D:/Research_works/Dock2MD/Claude/hface_trace_2026-11-11/`. The stored files date from the dates in each row; where a study was re-run the stored files are the ones the audit used.
- **Result** (records with hydrogens / with a stereocentre carrying an explicit hydrogen / with a wrong-face hydrogen at at least one such centre):

  | Study (stored files) | With H | Stereocentre + H | Wrong face |
  |---|---|---|---|
  | Population B P-xtal/F0 (`e28a50b`, 2026-09-06 files) | 596 | 460 | **304** |
  | Population B P-tmpl/F0 | 543 | 417 | 0 |
  | Population B re-run (`674930c`) | 581 | 447 | **0** |
  | Registry P-xtal/F0 (`04ad767`) | 138 | 113 | **81** |
  | Registry P-tmpl/F0 | 110 | 97 | 0 |
  | Population A stage 2 P-xtal/F0 | 512 | 278 | **105** |
  | Population A stage 2 P-tmpl/F0 | 512 | 278 | 0 |
  | Population A re-run | 509 | 275 | 0 |
  | Validation G stage 3, re-runs and template comparator (arms listed in the audit) | 40 to 108 | 19 to 46 | 0 |
  | Validation G redocking validator, confirmatory / runs | 658 / 157 | 386 / 132 | **133 / 50** |
  | Corpus redocking (VAL-003, 004, 005, 006) | 46 | 40 | **12** |
  | DEKOIS `screen_out` (Validations A and D) | 8,793 | 4,201 | **1,664** |
  | MD `param/ligand.sdf`, before / after DD-375 | 94 / 21 | 69 / 8 | 0 / 0 |
  | Population C production and 2026-11-02 re-run (control; 4 of 453 had no ligand found) | 449 + 449 | 214 + 214 | 0 |

  Every number equals the table of the 2026-11-07 audit.
- **The audit's "possible defect" is not one.** The audit reported that in 3 of 590 Population B builds (`8ERJ_WQF`, `8VOL_PTY`, `9MCZ_A1BJC`) the stored `*_reconstructed_ligand.sdf` and the ligand of `*_complex.pdb` differ by up to 7.37 A. Its comparison sorted the coordinate rows of each file independently and subtracted them; rounding to three decimals in one file changes the sort order. Reproducing that method gives 7.368, 2.646 and 3.165 A for the three. Comparing without sorting (each atom to its nearest atom in the other file) gives a **maximum of 0.0010 A** for all three, and 0.00 A atom by atom for `8VOL_PTY` and `9MCZ_A1BJC`. No package defect; no DD or DN is needed.
- **What it supports.** Before DD-375 (2026-10-16) about half of the stored Population B P-xtal builds that have a stereocentre with an explicit hydrogen carried a wrong-face hydrogen that the heavy-atom stereo oracle cannot see; the recorded Validation F verdicts are about heavy atoms and stand. After DD-375, the Population B re-run at `674930c` has none (0 of 447), and no MD ligand input in any DD-151 run was affected (0 of 94 before the fix).
- **What it does not support.** Any effect on PLIP interaction sets or on the Validation D BEDROC (not measured here; a one-target replay is in the audit's W3 report, not in the ledger); hydrogens that are not on a tripod face (rotors such as OH and NH2); the `e28a50b` Population B re-run outputs and any `04ad767` outputs that are not on disk; a second, independent detector; the claim that the tree behind the paper has no wrong-face hydrogens (the 0 of 447 is at `674930c`, and `9fede317` was not rebuilt here).
- **How to quote.** "Before the DD-375 fix, 304 of 460 stored Population B builds with a stereocentre carrying an explicit hydrogen had that hydrogen on the wrong face; after the fix none of 447 did (EV-BENCH-295)." The heavy-atom results are unaffected.
- **Related:** DD-375, EV-BENCH-264, EV-BENCH-266, EV-BENCH-287.

### Addendum to EV-BENCH-294 (2026-11-11): the same re-runs under the shipped environment (RDKit 2025.09.5) change no outcome

EV-BENCH-294 ran the workstation environment only. The same studies were run again under the shipped environment (`dock2md-ci`, RDKit 2025.09.5, the version `environment.yml` and `locks/` pin and the one the frozen Population C passes used), on the same `src/` as `9fede317` (`git diff 9fede317 -- src` empty), at most 4 workers under `nice` because another job was using the host. The driver is `validation/postfix_rerun_2026_11_11/run_postfix_ci.sh`; outputs are in `D:/Research_works/Dock2MD/Claude/postfix_rerun_2026-11-11/ci_rdkit2025/`. The driver refuses to run unless `dock2md` imports from the worktree's `src`; the import path and `rdkit 2025.09.5` are recorded.

- **T1:** 11 of 11 refused correctly (NEG-001..011).
- **T4 gated builds:** 138 builds, 117 completed, 21 typed refusals, 0 worker errors. Against the workstation-environment builds of the same day: 0 subjects with a different class, return code or outcome marker; 70 of the 117 built complexes are byte-identical and 47 differ, the same 47 of 117 as in EV-BENCH-293 (hydrogen coordinates only at that time; the position of the 47 differences was not re-examined here). The three-route comparison needs PoseBusters, which is not in this environment, and was not run.
- **T2 Population C:** the driver's labels are 453 built / 19 refused / 0 crashed, which under the freeze rule is **453 / 17 / 2** (see the addendum above); 0 outcome changes against the 2026-11-02 rerun, the same 2 explained changes against the frozen pass, and **all 1,397 built `.pdb` files are byte-identical** to the 2026-11-02 rerun.
- **T2 Population B (600 systems per arm):** P-xtal/F0 581 OK / 16 other error / 2 `ChiralInversionError` / 1 `StereochemicalAmbiguityError`; P-tmpl/F0 541 CFS / 56 CRASH / 3 SCE; **0 outcome changes** in both arms against the 2026-11-02 reruns.
- **Not run:** T3 (an MD run; environment-independent for these purposes only by assumption), T8, the slow tier. The MOL2 fix remains supported by unit tests only (EV-BENCH-294).
- **What it supports.** The workstation and shipped environments give the same outcomes on these studies after DD-479, DD-480 and DD-481, closing the "shipped environment not run" gap of EV-BENCH-294.

## EV-BENCH-296: the eleven registered negative controls through the shipped command line: 14 sub-runs, all refused with the intended typed error; none succeeded, none crashed

- **Date:** 2026-11-11. **Kind:** a new study, protocol written and committed before the official run (`validation/negative_cli/PROTOCOL.md`, driver `validation/negative_cli/run_negative_cli.py`, committed at `fae6c8f2`; the official run was at `d6f76a59`, a merge of that commit with `main` `dd2430e9`, `src/` identical to `dd2430e9`). Origin: the Call B review of 2026-11-11 (iii3) and register entry C11: the registered controls (`validation/negative/`, EV-BENCH-282/286/293/294) call internal functions, and for most of them any exception counts as a refusal. The protocol's approval was delegated by the owner to the orchestrating session ("do 1 and 2 you, or call opus").
- **Method.** The inputs are the files written by the existing writers of `validation/negative/cases.py`, unchanged (small synthetic fragments, not real structures). Each sub-run is one `python -m dock2md ...` process; classified from the process, not the exit code (refusals and crashes both exit 1, L43): **refused-intended** = non-zero exit, `DOCK2MD_OUTCOME: typed_error <Class>`, the class the original probe observed (NEG-005 and NEG-006 also accept `UnsupportedResidueError`, see the amendment below) and a stated phrase in the message; refused-other; crashed; succeeded (a failure of the control); no CLI route. Workstation environment (`dock2md`, RDKit 2026.03.6), GROMACS 2026.3 on `PATH`, one process at a time, `nice`. Output: `D:/Research_works/Dock2MD/Claude/negative_cli_2026-11-11/`.
- **Result (official run).** 11 of 11 cases **refused-intended**; 0 succeeded, 0 crashed, 0 refused-other, 0 with no route. Each sub-run took 0.5 to 0.8 s, so the refusals come before any heavy step.

  | Case | Command | Sub-runs | Class observed |
  |---|---|---|---|
  | NEG-001 | `prepare-complex` | PDB reference without CONECT; SDF reference with an empty bond block | `LigandDetectionError` (both) |
  | NEG-002 | `prepare-complex`, no `--ligand-resname` | two candidate ligands | `LigandDetectionError`, message contains `--ligand-resname` |
  | NEG-003 | `md prepare` (apo YAML) | chain gap | `PreparationError` |
  | NEG-004 | `md prepare` | LINK record with the ligand named; no LINK, auto-detected (both must be refused) | `LigandAdmissibilityError` (both) |
  | NEG-005 | `md prepare` (apo YAML) | selenomethionine mid-chain; at the N-terminus | `UnsupportedResidueError`, names `MSE` |
  | NEG-006 | `md prepare` (apo YAML) | molybdenum ion | `UnsupportedResidueError`, names `MO` |
  | NEG-007 | `build --engine vina` | truncated PDBQT | `PDBQTParseError` |
  | NEG-008 | `build --engine vina` | PDBQT with no pose | `FileParsingError` |
  | NEG-009 | `build --engine vina` | receptor using all 62 single-character chain identifiers | `ChainIDExhaustionError` |
  | NEG-010 | `build --engine generic -l` | an SDF pose 10,000 A from the origin | `CoordinateFieldOverflowError` |
  | NEG-011 | `md prepare` (apo YAML) | protein plus DNA | `UnsupportedResidueError`, names `DT` |
- **Route-finding trials and one amendment (disclosed).** Trial 1 (all cases): 7 of 11 refused-intended; the four `md prepare` apo cases (NEG-003, 005, 006, 011) failed with `MDWorkflowConfigError` because the driver's YAML had a production length shorter than two frame intervals; a driver error, fixed by using the shipped apo example's protocol values, not a package finding. Trial 2 (those four): NEG-003 and NEG-011 refused-intended; **NEG-005 and NEG-006 were `UnsupportedResidueError`** (DD-471's name-based residue check) and not the classes the original probes observed (`PreparationError` from `pdb2gmx`; `UnsupportedMetalError` from the DD-456 gate). The protocol was amended, before the official run and knowing those results, to accept either class for those two cases provided the message names the residue. **Consequence:** through the command line, the selenomethionine and molybdenum inputs are refused by an earlier check and never reach the inner layers (`pdb2gmx`; the metal gate) that the original probes exercise, so this study does not test those inner layers and the original probes do not test the earlier check.
- **What it supports.** For these eleven inputs, a user running the shipped command gets a typed, named refusal, not a crash or a silent success; the route to NEG-009 and NEG-010 exists (a 62-chain receptor through `build`; an SDF pose through `build --engine generic`). It answers the "controls only prove a Python exception was raised" objection for these inputs.
- **What it does not support.** That every malformed input is refused; behaviour on real structures (the inputs are minimal synthetic fragments, and in the NEG-005 fragment the ligand residue `LIG` is refused alongside `MSE`, so the refusal is not attributable to selenomethionine alone); another platform, RDKit version or the shipped environment; the membrane half of NEG-011. A refusal is not evidence that the refusal message is useful; only the named phrase was checked.
- **How to quote.** "Running the eleven negative-control inputs through the shipped command line gave a typed, named refusal in all eleven cases (14 sub-runs); none exited 0 and none crashed (EV-BENCH-296)."
- **Related:** EV-BENCH-282, 286, 293, 294, DD-471, DD-456, DD-473, L43.

## EV-BENCH-297: execution profiles checked on 2026-11-11: all three shipped profiles give a correct dry-run plan for `run` and `md run`; the local profile with `--detach` ran a one-ligand docking end to end; SSH and Slurm were not run on a live host

- **Date:** 2026-11-11. **Kind:** a check of the execution layer (DD-143, DD-144; frozen infrastructure; nothing in `src/dock2md/dispatch/` was changed) and of the three shipped profiles, requested by the owner. Not a pre-specified study; no rate or comparison is claimed. **Tree:** `src/` of `main` `ada7aff6` (this entry's PR changes only the profile files' comments, `docs/USAGE.md` and `docs/FEATURES.md`). Workstation environment `dock2md`; the machine had `ssh` and `rsync` but no `sbatch` and no `sshd`.
- **Dry runs (`--execution-dry-run`, connects to nothing).** `execution_local.yaml`, `execution_remote_ssh.yaml` and `execution_hpc_slurm.yaml` each gave exit 0 and a plan for `dock2md run` (the minimal workflow from `dock2md init`) and for `dock2md md run` (the shipped `examples/protein-ligand-basic/amber/project.yaml`). The local plan reads "attached local run: called in this process, no job script"; the SSH plan holds a job script that activates the conda environment and exports `OMP_NUM_THREADS`; the Slurm plan holds ten `#SBATCH` directives, `module load`, and `OMP_NUM_THREADS=${SLURM_CPUS_PER_TASK:-1}`. For SSH and Slurm, the shipped MD example **as shipped** is refused with `ExecutionProfileError`, because its inputs are `../receptor.pdb`, `../docked_complex.pdb` and `../reference_ligand.sdf`, outside the project folder that a remote run uploads; with the three files copied into the folder and the paths made relative, all three profiles give a plan. This is the portability check working as designed, not a defect of the profiles. `dock2md validate-config` refuses an execution profile by design ("has no `validate-config` kind"); the profile is checked when `--execution` reads it. A CI test, `tests/unit/test_dispatch_profile.py::test_every_shipped_execution_template_loads`, loads every shipped profile.
- **A real local detached run.** The T4 lysozyme receptor of the shipped example and 2-propylphenol (JZ4) as a one-compound library, Vina 1.2.5 at exhaustiveness 4, box centre (22.71, -25.26, -3.28) A from the crystal ligand, run as `dock2md run --config workflow.yaml --execution execution_local.yaml --detach` under `nice -n 10 taskset -c 0-3` (another job was using the host, load average about 12). Result: the submit returned a job id (the process id), the job ran as `bash dock2md_job.sh` and survived the submit, exit code file `dock2md_job.rc` = 0, `dock2md_job.out` holds the job log, and the run wrote `output/interactions.csv`, `interactions.summary.csv` (JZ4 `ok`, Vina affinity -5.815 kcal/mol, 9 interactions), `run_manifest.json`, `PROVENANCE.md` and `CITATION.txt`. The job's own time was 7 s (22:03:17 to 22:03:24, UTC+06). The submit command took about 50 s before the job started; on this loaded host a bare `dock2md --version` took 9.6 s and a dry run 3.7 s, and the rest of the delay was not decomposed, so it is reported as observed and not as a defect.
- **What it supports.** The three shipped profiles are well-formed and give correct plans for both commands; the local profile with `--detach` works end to end on a real (small) run and writes the files that the documentation now names. The documentation (`docs/USAGE.md`, the profile comments) now says what was and was not checked.
- **What it does not support.** Any run on a live SSH host or Slurm cluster (none was run; none is recorded in the ledger, and the DD-143 tests use an injected process runner with no network and a Slurm scheduler that "needs no cluster, no `sbatch` binary and no network"); that the placeholder host, partition or account of the SSH and Slurm templates exist; transfer, polling, cancellation or result download over SSH; performance or scaling of dispatched runs; a detached run on a GPU or of an MD simulation.
- **Evidence.** Raw outputs, the dry-run logs and the full job folder on `D:/Research_works/Dock2MD/Claude/execution_profiles_2026-11-11/`.
- **Related:** DD-143, DD-144, L52 of the manuscript's limitations register, EV-BENCH-293.

## EV-BENCH-298: the shipped SSH and Slurm execution profiles run against a real SSH host and a real single-node Slurm: 7 of 7 tests passed; the run found two defects (DD-482, DD-483) and a fresh-machine install from the lock files passed the fast suite apart from one environment-dependent test

- **Date:** 2026-11-11. **Kind:** a new check with a protocol written before the VM existed (`validation/dispatch_live_check/PROTOCOL.md`, with the driver `run_live_check.py` and the VM scripts `vm_provision.sh`, `vm_env.sh`). Closes the gap that EV-BENCH-297 and the manuscript's L52 recorded (no run on a live SSH host or Slurm). **Tree:** `src/` of `main` plus the template-comment commits, archive of commit `39978f83`; the DD-483 fix was validated separately (below).
- **Setup.** One Google Compute Engine VM (`e2-standard-4`, Ubuntu 22.04.5, `us-central1-b`), created at 16:24 UTC and deleted at 16:58 UTC (about 34 minutes; no instance or disk remains). A real SSH host with rsync; a real **single-node Slurm** from the Ubuntu package (`slurmctld` and `slurmd`, partition `debug`, accounting storage off, so `sacct` answers "Slurm accounting storage is disabled" and the poller must use the exit-code file; the package version was not recorded). The environment on the VM was built from `locks/conda-linux-64.explicit.txt` and `locks/pip.txt` (about 2.5 minutes), then `pip install --no-deps -e .`; Vina 1.2.5 release binary. The profiles are the shipped templates with only the fields their banners name edited (host, username, key, `remote_workdir`, conda environment; for Slurm 2 CPUs, a 10-minute walltime, partition `debug`, no GPU or account). Workflow: the shipped example (T4 lysozyme and 2-propylphenol, Vina, exhaustiveness 4). The driver ran on the workstation. Raw outputs on `D:/Research_works/Dock2MD/Claude/dispatch_live_check_2026-11-11/`.
- **Result, first run: T1 to T7 all passed.**

  | Test | Profile and command | Evidence |
  |---|---|---|
  | T1 | SSH, attached | exit 0; results downloaded; the local summary has the compound `ok`; job note `completed` |
  | T2 | SSH, `--detach` | submit exit 0 in 20 s with a job id and workspace; the remote `dock2md_job.rc` became 0; the results were **not** on the local side until fetched (the documented behaviour); `rsync` of the remote `output/` gave the compound `ok` |
  | T3 | SSH, attached, engine `smina` (not installed) | exit 1 with `DOCK2MD_OUTCOME: typed_error JobFailedError`; the remote `dock2md_job.out` was downloaded; job note `failed` |
  | T4 | Slurm, attached | exit 0; results downloaded; job notes `running` then `completed` |
  | T5 | Slurm, `--detach` | submit exit 0 in 11 s, Slurm job id 3; `squeue` showed it, then the exit-code file 0; not auto-fetched; manual `rsync` ok |
  | T6 | Slurm, attached, engine `smina` | exit 1, `JobFailedError`, the log downloaded; job notes `running` then `failed` |
  | T7 | Slurm, exhaustiveness 128, `monitor.timeout: 6` | exit 1, `JobTimeoutError`; 6 s later no `vina` process and nothing queued (the job was cancelled) |
- **Fresh-machine check (F).** On the VM, `pytest -m "not slow" -n 4`: **1 failed, 7,357 passed, 56 skipped in 6 min 36 s.** The failure, `test_redocking_validation.py::...::test_figure_is_on_by_default_and_writes_overlay_png`, is environmental: `pymol2` was installed but `import pymol` raised `ImportError: libGL.so.1: cannot open shared object file` (a headless machine has no libGL). `dock2md doctor` on the same machine printed `[OK] python: pymol2` and reported seven MISSING engines that were not installed on the VM (`gmx`, `smina`, `gnina`, `rbdock`, `rbcavity`, `autodock4`, `autogrid4`). Fixed as DD-482 (Dock2MD #560): `doctor` now imports `pymol2` and shows `[OFF]` with a libGL hint, and the test is guarded with the package's own `is_pymol_available()`; re-checked on the same VM (`doctor` prints `[OFF]`, the test skips with its reason, the five new tests pass).
- **Defect found by T1 (DD-483, draft PR #561, frozen `dispatch/`, needs the owner's sign-off).** The remote workspaces were created under `/home/<user>/~/dock2md/runs/<run>`: `shlex.quote` quoted the `~` of `remote_workdir: ~/dock2md/runs` (the shipped template's value and the code's default), so the remote shell did not expand it and created a directory literally named `~`. Nothing failed, because later steps use the absolute path `pwd` returns. With the change, T1 and T5 re-run against the same VM put their workspaces in `/home/<user>/dock2md/runs/...`; the unit test that pinned "resolved server-side" had not checked the quoting.
- **Observations, not defects.** A freshly booted VM could not resolve names for its first minutes, so the first provisioning attempt failed and the script now retries with IPv4 only. The submit commands returned in 11 to 20 s.
- **What it supports.** The shipped SSH and Slurm profiles, edited only as their banners say, work end to end against a real SSH host and a real Slurm: upload, remote run, polling (without `sacct`), download, `--detach` with a manual fetch, a failed job still downloading its log, a timeout cancelling the job; and the environment built from the lock files passes the fast suite on a fresh machine apart from a PyMOL/libGL dependence now fixed.
- **What it does not support.** A real HPC site (modules, partitions, QOS, accounts, shared filesystems, login-node rules), GPU or multi-node jobs, `sacct` accounting, performance or scaling, a dropped or slow network, large transfers, or any shell other than bash on one Ubuntu image. The VM's Slurm is a single node on the same machine as the submission host's SSH daemon. The slow tier and T3 were not run on the VM.
- **Related:** DD-143, DD-144, DD-482, DD-483, EV-BENCH-297, L52 of the manuscript's limitations register, Call B iii3 and iii6.

## EV-BENCH-299: the slow tier, T3 and T8 on the frozen main commit `79281d8e`: no failure in the package; one test fails when a conda environment is on PATH but not activated (issue #563), because the ACPYPE version probe then records `unknown`

- **Date:** 2026-11-11 to 2026-11-12. **Kind:** a labelled re-run of the slow tier and of T3 and T8 (protocols of EV-BENCH-288 and 292 reused), split over two machines because the workstation had to stay under four cores. Scripts: `validation/frozen_commit_checks/vm_gmx.sh`, `vm_checks.sh`. Raw logs: `D:/Research_works/Dock2MD/Claude/frozen_commit_checks_2026-11-11/` (`slow_tier.log`, `t3.log`, `t8_arm1.log`, `t8_arm2.log`, `local/engine_slow.log`, `vm_acpype_repro.sh`).
- **Tree.** Dock2MD `origin/main` `79281d8e` on both machines (VM: an archive of that commit, `PYTHONPATH` set to its `src`; workstation: a worktree at that commit, `dock2md.__file__` checked).
- **Part 1, a fresh VM** (`e2-standard-8`, Ubuntu 22.04, GROMACS 2026.3 built from the tarball, environment from `locks/`, RDKit 2025.09.5, the six untracked fixtures copied in; no Vina, smina, GNINA, rDock or AutoDock4). `pytest -m slow`: **1 failed, 58 passed, 56 skipped, 7,421 deselected in 2 h 18 min.** Of the 56 skips, 48 name an engine binary absent on the VM (Vina, smina, GNINA, rDock/Open Babel, AutoDock4), 7 name CGenFF inputs or `cgenff_charmm2gmx.py` (also skipped on the workstation), and 1 a local Pharmit build. This part therefore covers the GROMACS and ACPYPE tests, not the engine tests.
- **The failure.** `tests/integration/test_acpype_backend.py::test_real_acpype_parameterization_end_to_end`: `assert 'unknown' != 'unknown'` on `backend_tool_version`. **Root cause, reproduced on the same VM and tree (52 s each):** `ACPYPEBackend._probe_ambertools_version()` runs `conda list --json ambertools` with no `-n`/`-p`; the VM script put the environment's `bin/` on `PATH` without activating it, so conda queried `base` (`No packages match 'ambertools'`) and the backend recorded `unknown`. With `CONDA_PREFIX` set to the environment the same test passed; `conda list --json -n <env> ambertools` returns 24.8. So the package, not the test or the machine, loses the AmberTools version when the environment is not activated; the run still succeeds and only the provenance field is lost. Filed as issue #563; no fix made here (the probe is outside the frozen areas but feeds ligand-parameter provenance, so a fix would trigger the T3 re-run). The earlier note that this test "needs conda on PATH" named the symptom, not the cause.
- **Part 2, the workstation** (environment `dock2md`, RDKit 2026.03.6, GROMACS 2026.3, Vina, smina, GNINA 1.1, rDock, AutoDock4 present, `taskset -c 0-3 nice -n 10`, the six fixtures symlinked and not staged): the 14 files that skipped on engine binaries (`test_validation_driver.py`, `test_workflow_pipeline.py`, `test_vina_runner.py`, `test_smina_runner.py`, `test_run_engine*.py` four files, `test_pdbqt_companion_chemistry.py`, `test_gnina_runner_real.py`, `test_dd185_dock_screen_no_derivation.py`, `test_autodock4_runner.py`, `test_autobox_receptor_execution.py`, `test_autobox_execution.py`) with `-m slow`: **56 passed, 0 skipped, 0 failed in 23 min 31 s.** Not run on either machine: the CGenFF-dependent tests (CGenFF donepezil files and `cgenff_charmm2gmx.py` absent), the Pharmit test, and the rest of the slow tier on the workstation (already covered by Part 1 apart from the ACPYPE test, which passes when the environment is active).
- **Net slow-tier picture on `79281d8e`:** 58 passed on the VM plus 56 on the workstation plus the ACPYPE test (passed with an active environment); 0 package failures; 7 tests unrun for lack of CGenFF inputs and 1 for lack of Pharmit. Compared with the 2026-11-09 run (EV-BENCH-293: 105 passed, 0 failed, 10 skipped on one machine) the split is not a like-for-like repeat; the two parts together cover the same tests except those named as not run.
- **T3** (`examples/protein-ligand-basic/amber`, `md run --threads 8`, VM): exit 0, six stages, `analysis/report.md` written, `CITATION.txt` lists ACPYPE and not Meeko. Whole run 16 min on an idle 8-vCPU VM (against 125 min and 39 min on loaded hosts in EV-BENCH-293 and 294; not a performance claim).
- **T8** (preparation only): arm 1: 1LYZ ran, 10 typed refusals; arm 2: 1RX2 and 2BAT ran after recorded alteration, 2RH1, 2J5F and 3HS4 typed refusals. Identical to EV-BENCH-293, **0 class changes**; no silent input, nothing crashed.
- **What it supports.** On `79281d8e` the GROMACS, ACPYPE and docking-engine slow tests pass (given an activated environment), T3 and T8 are unchanged, and a fresh Linux VM can build GROMACS and run the MD worked example from the lock files.
- **What it does not support.** Any speed claim; CGenFF-dependent behaviour; the shipped-environment result of the engine tests; GPU runs; behaviour on macOS or Windows.
- **Related:** EV-BENCH-288, 292, 293, 298; issue #563.

### Addendum to EV-BENCH-299 (2026-11-12): the ACPYPE version probe now reads the environment that owns `acpype` (issue #563)

`ACPYPEBackend._probe_ambertools_version` now takes the AmberTools version from `conda-meta/ambertools-*.json` of the environment that contains the `acpype` executable, then of `sys.prefix`, then from `conda list` (the old behaviour), and when all fail logs one warning with each reason and the remedy instead of recording `unknown` silently. Checked: four unit tests (`tests/unit/test_acpype_version_probe.py`: owning environment, not-activated environment with conda looking at an empty base, logged reasons, `conda list` fallback), and a direct call against the real `dock2md` environment with `CONDA_PREFIX` unset and `conda` off `PATH`, which returned 24.8. **Not re-verified end to end:** the originally failing slow test, re-run that way on the workstation, hit its own 300-second `acpype` limit because the machine was loaded (load average about 10), so it neither confirms nor contradicts the fix; it passed on the VM with the environment active before the fix. The T3 re-run that a change to ligand-parameter provenance calls for has not been done; the change only affects how the version string is found, not the parameters. Runs made before this fix may carry `unknown` in `backend_tool_version`.

## EV-BENCH-300: redocking on an external set (Astex Diverse, 85 complexes, three seeds): `validate-docking` ran 66 of 85 and succeeded on 47; it agrees with a standalone Vina and Meeko script on 28 of 30 co-run systems and with published Vina on 62 of 66; 19 refusals, no crash; the refusals expose a buried-cause message (#568) and intermittent receptor preparation (#569)

- **Date:** 2026-11-12. **Kind:** a new study with a protocol committed before any docking output (`docs/validation/REDOCKING_EXTERNAL_PROTOCOL_2026-11-12.md`, `f87ed26a`); drivers `validation/redocking_external/run_arms.py` and `analyse.py`; results `docs/validation/REDOCKING_EXTERNAL_RESULTS_2026-11-12.md` and `..._ANALYSIS_...md`. It addresses the gap `EV-BENCH-290` left under "Not shown" (no external set).
- **Tree.** `f87ed26aea07b9ada8532194d773d0563887ec4b` (`origin/main` `5ccb3574` plus the protocol and driver files; `src/` identical to main). `dock2md.__file__` checked against the worktree by the driver. Vina 1.2.5, Meeko 0.7.1, spyrmsd 0.9.0, RDKit 2026.03.6, 6 threads, workstation environment.
- **Data.** The Astex Diverse Set (85 complexes) from the PoseBusters paper's Zenodo record 8278563 (CC-BY 4.0, md5 recorded in the protocol), unmodified; the published per-complex Vina results were read from the same record (50 of 85, reproducing the 58 % of the paper).
- **Result (seed 101, primary).** Arm A (the tool, default path): 66 systems ran, **19 refused with a typed Dock2MD error, none crashed**; top-scored pose within 2.0 A (symmetry-corrected) on **47 of 85 (55.3 %, Wilson 95 % 44.7 to 65.4), 47 of the 66 that ran (71.2 %)**; seeds 202 and 303 gave 45 and 44. Arm B (standalone Meeko + Vina script, same box rule): 32 ran, 21 within 2 A. Arm B25 (published 25 A cube): 32 ran, 19. On the 30 systems A and B both ran, the outcome agreed on 28; on the systems A ran, it agreed with published Vina on 62 of 66. The tool's reported RMSD matched an independent `spyrmsd` recomputation in all 196 runs (largest difference 0.0000 A); the tool's box matched the script's box to 0.0005 A.
- **The 19 refusals.** 17 at receptor preparation (Meeko has no residue template for a cofactor or glycan: HEM 5 systems, glycans 6, others one or two; or Hg and V have no covalent radius) and 2 where the hydrogen guard (F-C1) refused the rebuilt hydrogens of the crystal ligand before any docking (`1S3V_TQD`, `1XOQ_ROF`; corrected 2026-11-13: this entry first said the top-scored pose, an unverified attribution; the docked poses are the same as in `run` and reconstruct, and the two systems complete in `run`, EV-BENCH-304; issue #582). The driver's heuristic labelled three of these "crashed"; the tool's outcome marker classifies all as refusals.
- **Findings.** #568: the receptor refusals bury their cause under Meeko warnings and paths. #569: Meeko receptor preparation is intermittent for some receptors: `1SG0_STL` ran at seeds 101 and 202, was refused at 303, and failed 2 of 10 direct repetitions with two different `RuntimeError`s; the refusal count was 19, 19 and 21 for that reason.
- **What it supports.** "On the Astex Diverse Set the default redocking path of `validate-docking` ran 66 of 85 systems, succeeded on 47 at the primary seed, matched a standalone Vina + Meeko script on 28 of the 30 systems both ran and published Vina on 62 of 66; the other 19 were refused with a typed error, none crashed."
- **What it does not support.** A success-rate estimate for new targets; the claim that the tool runs more systems than standard practice (arm B used Meeko defaults without flags and did not complete on 53 systems, which a flag-tuned script would reduce; only the 30 co-run systems are a valid comparison); attribution of any gap to the published result (different box, exhaustiveness not read from the unreadable supplement); behaviour of other engines; PoseBusters validity of the poses (not run); the PoseBusters Benchmark set (not run).
- **Where.** Heavy outputs `D:/Research_works/Dock2MD/Claude/redocking_external_2026-11-12/`.
- **Related:** `EV-BENCH-284`, `EV-BENCH-290`, DD-097, DD-214, DD-444, issues #568 and #569.

## EV-BENCH-301: docked-pose hand-over on 32 Astex systems: Dock2MD returned the declared ligand on all 505 Vina poses (two ligand preparations), Meeko export equalled it only for Meeko-prepared poses, Open Babel conversion reproduced none

- **Date:** 2026-11-12. **Kind:** a new study with a protocol committed before any output (`docs/validation/DOCKED_POSE_HANDOVER_PROTOCOL_2026-11-12.md`, `b3422545`); driver and analysis `validation/docked_pose_handover/`; results `docs/validation/DOCKED_POSE_HANDOVER_RESULTS_2026-11-12.md`. It answers the limit that the headline chemistry-fidelity studies start from crystal coordinates (T7, the docked-pose arm), without a new success-rate claim.
- **Tree.** `fb6083d3c272ae3c6cf2e5b6f19cfef78ca5e042` (`origin/main` `e429fc31` plus the protocol and driver; `src/` identical to main). Vina 1.2.5, Meeko 0.7.1, Open Babel 3.1.0, RDKit 2026.03.6.
- **Design.** The 32 Astex Diverse systems whose standalone Vina arm completed in `EV-BENCH-300`. Poses from a Meeko-prepared ligand (P1, 250 poses) and from an Open Babel-prepared ligand (P2, 255 poses; new Vina runs, same box and seed). Routes: Dock2MD (`build` then `reconstruct-ligand`), Meeko `mk_export`, Open Babel conversion. Outcome: standard InChI of the returned ligand against the reference ligand, layer by layer.
- **Result.** P1: Dock2MD 250 of 250 identical, Meeko 250 of 250, Open Babel 0 (235 differ, 15 unreadable). P2: Dock2MD 255 of 255 identical, Meeko 0 (246 refused, 9 crashed with a `TypeError` on one system), Open Babel 0 (239 differ, 16 unreadable). Dock2MD: no refusal, no failure.
- **How to read it.** Dock2MD's identity is partly by construction (its chemistry comes from the reference). Meeko equals Dock2MD on Meeko-prepared poses, so there is no advantage there; the difference is any-PDBQT input with a reference. The stereochemical gate was not exercised (Vina preserves chirality); its evidence is `EV-BENCH-291`. Dock2MD needs a reference ligand, the other routes do not.
- **What it does not support.** Superiority over Meeko on Meeko-prepared input; behaviour with other engines or ligands outside the Astex set; the stereo gate on docked poses; cofactor-bearing receptors (excluded by the system selection, see `EV-BENCH-300`).
- **Deviation.** The driver ran poses 1 to 9; Vina returned fewer for some ligands; rows for the 213 non-existent poses are excluded and counted in the analysis (otherwise 38 and 33 spurious failures for Dock2MD).
- **Where.** `D:/Research_works/Dock2MD/Claude/docked_pose_handover_2026-11-12/`. **Related:** `EV-BENCH-291`, `EV-BENCH-300`.

## EV-BENCH-302: required-interaction filtering, Dock2MD against LigGrep, on 32 Astex systems (132 crystal-derived hydrogen-bond tests, 1,043 test-pose rows): the tools agree on 71 % of rows and Dock2MD is the stricter; the test definition favours LigGrep, so no accuracy ranking is claimed

- **Date:** 2026-11-12. **Kind:** a new study with a protocol committed before any output (`docs/validation/LIGGREP_FILTER_PROTOCOL_2026-11-12.md`, `9aa5a2ea`); drivers `validation/liggrep_comparison/`; results `docs/validation/LIGGREP_FILTER_RESULTS_2026-11-12.md`, the analysis and the list of differing rows beside it. The owner approved this as the one tool-versus-tool measurement for the interaction-filtering feature.
- **Tree.** Dock2MD `841caa99971b7fd5f529da79ada9f43a2d48841b` (`src/` unchanged). LigGrep 1.0.0, commit `4902aad43e5607fbc8d06a1d122f0309f3c9ffb9`, cloned to a scratch folder (not installed), run in a throwaway Python 3.10 environment (RDKit 2026.03.6, NumPy 2.2.6, SciPy 1.15.2) because LigGrep's bundled `six` fails on Python 3.12; both were deleted afterwards.
- **Design.** The 250 Vina poses of the 32 Astex systems (the Meeko-prepared poses of `EV-BENCH-301`). A test is a receptor residue with an N or O atom within 3.5 A of a ligand N or O in the crystal complex (132 tests; no angle, no PLIP). Dock2MD: `screen --require-features CHAIN:RESNAME_NUM:hydrogen_bond`, judged per pose. LigGrep: a ligand `[#7,#8]` within 3.5 A (primary) or 4.1 A of the named receptor atom, any partner atom passing. Near-native poses: RMSD at most 2 A; wrong: above 4 A (symmetry-corrected).
- **Result.** Same outcome on 743 of 1,043 rows (71 %) at 3.5 A and 749 (72 %) at 4.1 A. At 3.5 A: both pass 267, only Dock2MD 81, only LigGrep 219, neither 476. Where LigGrep passes and Dock2MD rejects the closest ligand N/O is at a median 3.05 A (a close contact PLIP did not call a hydrogen bond; cause not traced); where Dock2MD passes and LigGrep rejects, 3.84 A. Pass fractions in near-native / wrong poses: Dock2MD 75/155 (48 %) / 161/587 (27 %); LigGrep 3.5 A 126/155 (81 %) / 199/587 (34 %); LigGrep 4.1 A 140/155 (90 %) / 249/587 (42 %).
- **How to read it.** The tests were defined by a simple N/O distance, which is LigGrep's own kind of test and not PLIP's hydrogen-bond definition, so the behaviour figures **favour LigGrep by construction**; they are not a ranking of accuracy. The two tools encode different notions of a required interaction: a proximity test on a named atom (LigGrep) and a typed interaction with a residue judged by PLIP (Dock2MD).
- **What it does not support.** Which tool is more accurate; claims about interaction types other than hydrogen bonds, other targets, enrichment or speed; the cause of the 219 rows Dock2MD rejected beyond distance.
- **Not done, proposed.** The same comparison with tests defined by PLIP on the crystal complex (Dock2MD's terms).
- **Deviation.** The first parser counted LigGrep's rejected poses as passes; found by the smoke test on `1VCJ_IBA`, fixed before the study.
- **Where.** `D:/Research_works/Dock2MD/Claude/liggrep_comparison_2026-11-12/`. **Related:** `EV-BENCH-301`, `EV-BENCH-300`, EV-LIMIT-021 (the required-feature gate had rested on one fixture; this adds 132 tests on real structures, as a comparison with another tool, not as a validation of correctness).
- **Erratum, 2026-11-13 (see `EV-BENCH-303`).** The driver recorded the 45 rows of `1U4D_DBQ`, whose poses LigGrep cannot read (Vina's macrocycle closure atom types `CG0` and `G0`), as LigGrep rejections, and the results text says no row was excluded; that is wrong. With those rows excluded (998 of 1,043 used; original files untouched, re-analysis `validation/liggrep_comparison/reanalyse_ev302_excluding_unreadable.py`): same outcome 717 (72 %) at 3.5 A and 723 (72 %) at 4.1 A; both pass 267, only Dock2MD 62, only LigGrep 219, neither 450; near-native / wrong: Dock2MD 75/155 (48 %) / 143/547 (26 %), LigGrep 3.5 A 126/155 (81 %) / 199/547 (36 %), LigGrep 4.1 A 140/155 (90 %) / 249/547 (46 %). Conclusions unchanged. The "Not done, proposed" PLIP-defined arm was run as `EV-BENCH-303`.

## EV-BENCH-303: required-interaction filtering, Dock2MD against LigGrep, tests defined by PLIP on the crystal complex (80 tests in 31 Astex systems; 77 tests in 30 systems, 612 test-pose rows, usable): the tools agree on 81 % of rows and pass near-native poses equally often; the test definition favours Dock2MD, so no accuracy ranking is claimed

- **Date:** 2026-11-13. **Kind:** the complement of `EV-BENCH-302`, a protocol addendum committed before any output (`docs/validation/LIGGREP_FILTER_PLIP_ADDENDUM_2026-11-13.md`, `2fb56aad`); drivers `validation/liggrep_comparison/run_liggrep_plip.py`, `analyse_liggrep_plip.py`; results `docs/validation/LIGGREP_FILTER_PLIP_RESULTS_2026-11-13.md`, the analysis and the list of differing rows beside it.
- **Tree.** Dock2MD `202249ac82a7f0e9ad16c4989252bb0393c974b2` (`origin/main` `1bee854f` plus the protocol and drivers; `src/` unchanged). LigGrep commit `4902aad43e5607fbc8d06a1d122f0309f3c9ffb9`, scratch clone, throwaway Python 3.10 environment, both deleted afterwards.
- **Design.** Same 250 Vina poses of 32 Astex systems. A test is a receptor residue with a hydrogen bond that PLIP reports on the crystal complex (`interactions --complex-dir`; 80 tests in 31 systems). Dock2MD: `screen --require-features CHAIN:RESNAME_NUM:hydrogen_bond`; a residue-only variant (any PLIP interaction at the residue) read from the same run; LigGrep: `[#7,#8]` within 3.5 A (primary) or 4.1 A of the atom PLIP named.
- **Tool failure, and the one difference that is not definitional.** LigGrep cannot read the poses of `1U4D_DBQ` at all (9 of 9: Vina's macrocycle closure atom types `CG0` and `G0` in the PDBQT make RDKit fail), while Dock2MD reconstructed and analysed the same poses; its 27 rows (3 tests) are excluded and counted, leaving 77 tests in 30 systems. The same holds for the 45 rows of that system in `EV-BENCH-302`. It is a limit of LigGrep's PDBQT reading, shown on one system. The first run counted them as rejections (driver defect, found by tracing rows with a ligand N/O 2.8 to 3.3 A from the partner atom); it was superseded and the arm rerun from empty on the fixed tree (addendum section 8; the first run is kept outside the repository and is not data).
- **Result.** Same outcome on 493 of 612 rows (81 %) at 3.5 A, 527 (86 %) at 4.1 A, 480 (78 %) for the residue-only variant. At 3.5 A: both pass 214, only Dock2MD 60, only LigGrep 59, neither 279. Dock2MD passes and LigGrep rejects at a median closest N/O of 3.85 A (PLIP accepts up to 4.1 A); LigGrep passes and Dock2MD rejects at 3.10 A, where PLIP reports nothing at the residue in 47 of 59 rows and only other types in 12. Near-native / wrong: Dock2MD hydrogen bond 77/96 (80 %) / 108/339 (32 %); residue only 81/96 (84 %) / 133/339 (39 %); LigGrep 3.5 A 77/96 (80 %) / 107/339 (32 %); LigGrep 4.1 A 86/96 (90 %) / 139/339 (41 %).
- **How to read it.** Tests defined by PLIP are Dock2MD's own kind of test, so this arm favours Dock2MD by construction, as `EV-BENCH-302` favoured LigGrep. Read together: with a distance-defined test LigGrep keeps more near-native and more wrong poses; with a PLIP-defined test the two pass near-native poses equally often (80 %) and wrong poses almost equally (32 %). The earlier gap came largely from what counts as the required contact.
- **What it does not support.** Which tool is more accurate; other interaction types, targets, enrichment or speed; that a pose losing a crystal hydrogen bond is wrong. The residue-only variant reads `interactions.csv` rather than going through `binding_requirements`; its mix of interaction types was not counted.
- **Where.** `D:/Research_works/Dock2MD/Claude/liggrep_comparison_plip_2026-11-13/`; superseded first run `..._run1_superseded/`; corrected EV-BENCH-302 analysis `liggrep_comparison_2026-11-12_corrected/`. **Related:** `EV-BENCH-302`, `EV-BENCH-301`, EV-LIMIT-021.
