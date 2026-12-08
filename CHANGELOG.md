# Changelog

All notable changes to Dock2MD are recorded here. The format follows
[Keep a Changelog](https://keepachangelog.com/en/1.1.0/), and the project
adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

This file starts empty of history on purpose. Dock2MD's development record
was kept in `docs/DESIGN_DECISIONS.md` (every design decision, `DD-<n>`),
`docs/EVIDENCE_LEDGER.md` (everything measured, `EV-<n>`), and
`validation/corpus.yaml`, and reconstructing a reliable per-version list
from those after the fact would be a second, worse copy of them. Versions
below are therefore recorded from **0.2.0 forward only**, and the
authorities above remain the source of truth for anything earlier.

## [Unreleased]

### Changed

- **OpenMM engine promoted to Stable (`DD-510`, `EV-BENCH-320`):** Validated across 25 Colab GPU runs (`VAL-002`/`VAL-004`/`VAL-006` GAFF2, `VAL-007` CHARMM36, `VAL-002` OpenFF at 0.9 nm, `VAL-001` apo, and CUDA `SIGTERM` + resume). Fixes in PR `#7` (`356cd711`) and PR `#8` (`c84f7fad`) aligned CHARMM36 switching (`1.0–1.2 nm`) and `DispCorr=no`, fixed `Modeller.addSolvent` CHARMM vdW exclusion radii via `_SolventRadiusForceFieldProxy`, deduplicated base CHARMM36 `<UreyBradley>`/`<NBFixPair>` entries, and restored `VAL-007` `P:GLN102` H-bond parity (`0.9800` vs GROMACS v1 `0.9802`, `p = 0.7609`).
- **MD Protocol v2 promoted to Stable (opt-in) (`DD-511`, `EV-BENCH-321`):** Refined in PR `#9` (`57677a32`) and validated across 12 Colab GPU runs (`VAL-013`, `VAL-004`, `VAL-003`, `VAL-006`): receptor-aligned PBC-unwrapped `w3` gate (`0/12` false flags), true `100 K -> target_T` linear annealing (`12/12` verified), and softened `1000 -> 400 -> 100 -> 0 kJ/mol/nm²` restraint ladder (`2/4` DD-348 `supports`, `0/4` `worse`, `2/4` mechanistic `clearly_improves`). **MD Protocol v1 remains strictly frozen and the shipped default.**

## [0.5.1] - 2026-11-30

Patch release adding experimental **macOS (Apple Silicon)** and **native Windows CLI** support and migrating CI to GitHub-hosted multi-OS runners (`DD-509`, `EV-BENCH-319`). **Zero scientific, algorithmic, MD Protocol v1, execution/resume infrastructure, or benchmark changes relative to `v0.5.0`** (manuscript archive: tag `v0.5.0`, `doi:10.5281/zenodo.24650808`).

### Added

- **Experimental macOS (Apple Silicon `arm64`) full-stack support (`DD-509`, promotes `DN-023`):** verified on GitHub-hosted `macos-15` (macOS 15.8.2, `arm64`, Python 3.12, `spawn`) with `environment.yml` (including working PyMOL overlay figures), separate conda-forge `vina=1.2.5`, `smina=2020.12.10`, and `gromacs=2026.3` (`ARM_NEON_ASIMD`), covering the full fast test suite, multi-worker `spawn` docking, APFS case-insensitive retention, ACPYPE/GAFF2 parameterization, OpenMM `8.5.2` CPU backend & resume, and end-to-end GROMACS apo and protein-ligand GAFF2 MD (`EV-BENCH-319`).
- **Experimental native Windows CLI (`win-64`, PowerShell & `cmd.exe`) support (`DD-509`):** new `environment-windows.yml` (preserving conda-only `plip=3.0.0`, `openbabel=3.1.1`, `rdkit=2025.09.5`, `openmm=8.5.2`, `parmed=4.3.1`, `openff-toolkit=0.18.1`, `pymol-open-source`, and all pip extras while omitting only the three upstream AmberTools-blocked packages: `ambertools`, `acpype`, `openmmforcefields`), verified on `windows-latest` with separate conda-forge `smina=2020.12.10` and official `vina_1.2.5_win.exe` across PowerShell + `cmd.exe` `doctor`, the fast test suite, real multi-worker `spawn` docking/retention, and OpenMM `8.5.2` apo MD + resume (`EV-BENCH-319`; WSL2 remains the documented path on Windows for ACPYPE/GAFF2, GROMACS MD, and OpenMM complex-mode preparation).
- **GitHub-hosted multi-OS CI:** migrated `.github/workflows/tests.yml` to `ubuntu-24.04`, upgraded `.github/workflows/tests-macos.yml` to four parallel `macos-15` jobs, and added `.github/workflows/tests-windows.yml` on `windows-latest`.
- **Platform metadata & documentation:** added `Operating System :: MacOS` and `Operating System :: Microsoft :: Windows` classifiers to `pyproject.toml`, documented macOS and native Windows setup and boundaries in `docs/INSTALL.md` and `README.md`, and added `.gitattributes` (`text=auto eol=lf`) so checksummed validation assets and Markdown ledgers stay LF-identical across OS checkouts without dirtying fresh clones.

### Fixed

- **Windows & `spawn` runtime portability (`DD-509`, zero frozen files touched):** added Win32 `kernel32` Toolhelp/`OpenProcess` process-tree inspection and liveness checks (`run_engine/termination.py`, `md_progress.py`) plus `SIGTERM` fallback where `SIGKILL` is absent; guarded Windows reserved device stems (`CON`, `PRN`, `AUX`, `NUL`, `COM1`–`9`, `LPT1`–`9`) in `writer.sanitize_identifier_for_filesystem`; reconfigured Windows `stdout`/`stderr` with `errors="replace"` in `cli/__init__.py` and added explicit `encoding="utf-8", errors="replace"` across 18 non-frozen `subprocess.run` sites; added `shutil.copytree` fallback for Windows directory symlinks in `preparation_engine.py`; added platform-specific `win32`/`darwin` install hints in `cli/doctor.py`; lazy-imported `openmmforcefields.generators.SystemGenerator` in `openmm_backend.py` so native Windows runs OpenMM apo/simulation/resume cleanly and raises an actionable `DependencyMissingError` when complex/CHARMM preparation needs `openmmforcefields`; and fixed LF/POSIX cross-platform path/hash handling in `validation/acquire_population_c.py` and `validation/archive_protocol_v1.py`.

## [0.5.0] - 2026-11-23

### Added

- A failed command now also prints one machine-readable line to stderr, `DOCK2MD_OUTCOME: typed_error <ExceptionClass>` for a condition Dock2MD anticipates (a refusal, an input fault, a failed external tool) and `DOCK2MD_OUTCOME: unexpected_error <ExceptionClass>` for an unanticipated exception (a crash), plus `DOCK2MD_OUTCOME: interrupted` on Ctrl-C, `DOCK2MD_OUTCOME: reported_failure exit_code=<n>` when a command reports its own failure and returns nonzero, and `DOCK2MD_OUTCOME: exit_requested exit_code=<n>` for a usage error (DD-462, issue #484). Exit codes are unchanged (1, and 130 on interrupt), so scripts that test for them keep working; a successful run prints nothing new. The class name separates a refusal from an input fault.
- `docking.seed` for `vina`, `smina` and `gnina` in the workflow YAML (DD-413, issue #429). With it, identical inputs give identical poses and scores; without it the engine still chooses its own seed, as before. Not available as a flag, and not for AutoDock4 or rDock.
- Negative controls NEG-001 to NEG-006 as runner probes (DD-430): a bond-less reference SDF, a covalent ligand without a LINK record, a complex-mode receptor carrying HETATM modified residues, and the input-integrity cases are now exercised, and nine of the ten corpus cases refuse correctly (was five). The findings they filed (DD-431 to DD-435) are fixed by #449.
- `run_stage.receptor_preparation.altloc` in `run_manifest.json` records the alternate-location code receptor preparation used, whether it was chosen automatically or explicitly, the residues affected and the per-residue occupancies (DD-463, issue #504). Record-only; the code Meeko receives is unchanged. The warning no longer tells `run` and `dock` users to pass `--default-altloc`, which only `validate-docking` accepts.
- `run` and `dock` log one warning per ligand when the ligand is a macrocycle (a ring of 12 or more atoms) or when Meeko wrote its macrocycle atom types (`CG<n>`, `G<n>`) into the prepared PDBQT; poses of such a ligand can come back with the ring open and these commands do not check ring closure (DD-470, issue #523). Warning only; nothing about poses, scores or outcomes changes.
- `locks/` holds the exact conda (217 packages) and pip (54 packages) set of the CI environment for linux-64, with the rebuild recipe and what was and was not checked.
- The run manifest's `run_stage.receptor_preparation` records, when Meeko had to build a residue template for the receptor (a cofactor or additive it has no stored template for, downloaded from rcsb.org at run time), the residue names and the SHA-256 of the receptor PDBQT it produced (DD-491, issue #591). Record-only: nothing is added for a receptor whose residues Meeko already knows, and the resume fingerprint is unchanged.
- `run` and `dock` accept `--strict`: exit 1 on any failed compound or when none passed, and one closing warning for a partial failure. The default exit codes (DD-372, DD-462) are unchanged (DD-486).
- A score threshold whose sign contradicts the engine's score direction is warned about when the configuration is read, in the workflow file and for `--score-threshold`; sign only, never a refusal (DD-487).
- `dock` accepts `--resume [auto|always|never]`, with the meaning it has for `run` (the bare flag is `always`, an explicit flag beats `execution.resume` in the YAML). Until now a `dock` run's resume mode could only be set in the workflow file.
- Alternative spellings of flags that already existed, so a name learned on one command works on the next; nothing was removed or renamed: `--score-cutoff` on `dock` and `run`, `--score-threshold` on `interactions` and `screen`, `--box-padding` on `box`, `-o`/`--output` on `md plot` and `chembl retrieve`, and `--threads` on `validate-docking`. Seven options that had no help text (`build`, `batch`, `screen`) now have it.
- `numpy` is declared as a core dependency; it was imported unconditionally at module level by several modules but not listed.
- A missing MDAnalysis, SciPy, Matplotlib or ParmEd now stops with the package named, what needed it and the command that installs it, instead of a bare `ModuleNotFoundError` (fifteen function-local imports, through one guard, `optional_imports.py`). A missing PLIP in the two helpers that import it on their own raises the same `PLIPError` as `PLIPRunner.analyze`.
- `md prepare` and `md run` gate severe non-covalent ligand–protein heavy-atom overlaps below `0.75 * (r_vdW_lig + r_vdW_prot)` (`STERIC_CLASH_VDW_RATIO = 0.75`, matching PoseBusters' `clash_cutoff`) before ligand H-addition/parameterization, controlled by `steric_clash.policy` (`refuse` default, or `acknowledge` which logs a warning and, under `md run`, records acknowledged clashes in `structure_triage`; DD-498, PR #606). Calibrated over 652 evaluations (`[0.7073, 0.7790]` separation gap).
- `dock2md md prepare` writes schema `dd324-v2` `prepared.json` including `dock2md_version`, `python_version`, `created_at_utc`, structured `ligand_parameterization` tool versions, plaintext SHA-256 digests of derived `.top`/`.itp`/`.gro` inputs, raw `source_inputs` SHA-256 checksums, and `command_line` argv (`run_manifest.json` remains exclusive to `md run`; DD-499, PR #606).
- Opt-in unspecified-stereo policy (default `warn` unchanged; DD-500, PR #606): `run` and `dock` accept `--undefined-stereo [warn|refuse]` and `workflow_standard.yaml` accepts `ligand_preparation.undefined_stereo`, while `chembl` accepts `structure.undefined_stereo` in its YAML config (no `chembl` CLI flag). Under `refuse`, inputs lacking 3D coordinates that leave any tetrahedral stereocentre (CIP `?` or MDL wavy bond) or E/Z double bond (unspecified or MDL crossed bond) undefined refuse before ETKDG embedding with `LigandPreparationError` (`molecules_undefined_stereo_rejected` tracked in ChEMBL funnel counts/provenance).
- `dock2md reconstruct-ligand` now also accepts standalone single- and multi-pose docking files (`-d`/`--docking`/`--pose-file`, `--pose N`, `--engine`) alongside `-c/--complex` (DD-504), enabling direct MD-quality ligand reconstruction without requiring a protein–ligand complex PDB; exposes the new workflow as standalone **Stage 4b** (hiding the pose-number selector automatically on single-pose files) in Colab notebook `v3.12` alongside Stage 2–9/`§7b` state-machine and UX fixes.
- `run` and `dock` record raw `receptor`, `ligands` (regular file, deterministic ligand-directory digest with `file_count`, or `inline_smiles`), and optional `ligand_reference`/`autobox_ligand` SHA-256 digests in `run_manifest.json` (`run_stage.input_provenance.user_inputs`) and `PROVENANCE.md` (DD-501, PR #606).
- `export-dataset` accepts non-ChEMBL activity/decoy CSVs via `identifier` auto-detection (`molecule_chembl_id` first, then `identifier`, refusing Dock2MD pose/interaction tables) and an explicit `--label-id-column` flag (also `label_id_column` in `export_dataset.yaml` and `model_dataset.yaml`), supports UTF-8 BOM and whitespace-trimmed headers, enforces regular-file and `validate-config` preflight checks, records `labels.id_column` in `dataset_manifest.json`, and gains a dedicated section in `Dock2MD Command Reference.md` (DD-503).

### Fixed

- Closed four declarative configuration-contract and ranking defects (DD-507, PR #616): `profile_csv` residues are now validated against the receptor PDB at config load and `_` blank-chain wildcards match any chain across `curated_profile_coverage`, `compute_retention`, and `rank_compounds`; untyped `- H:RES` contacts now grade properly under `important_residue_coverage.geometry` (`matched_feature_keys` reads `.residue` via parsed-tuple comparison); `interactions --config` in `interactions_csv:` mode now forwards `eligibility_expression` and reduces multi-pose rows to one representative per compound; and Python-API-only `curated_site_contact_score` is now refused at YAML config load (`enabled: false` remains inert, `load_rank_config(..., curated_site=...)` preserved).
- Remediated 24 confirmed P0/P1 reliability and data-integrity defects (`C1-01`–`C8-03`) surfaced by the pre-release audit (DD-506): connectivity/bond-length validation in `AtomMapper` and `LigandComparator`, flat-2D/multi-fragment `.mol2` gating in reconstruction and MD build, element-aware X–H length bounds (fixing selenol `-SeH`), UTF-8 BOM & trailing-space MOL2/CSV/PDB/PDBQT handling, multi-`MODEL` receptor refusal and implicit-H 3D completion in MD builds, blank-element and deuterium/tritium atom counting, sanitized/collided/sharded SDF lookup + finite numeric checks + single `representative=1` in `export-dataset`, sharded/SHA-256-disambiguated MD run discovery, strict workflow box/knob/path validation and `output.run_manifest: false`, ranking-free `binding_requirements` evaluation and resume/coordinates/`property_filter` compatibility hardening, OpenMM `prepared.json` checksum verification, CHARMM-GUI `.mol2`/`.mol`/`.pdbqt` resname handling, sentinel suppression in `PROVENANCE.md`/`CITATION.txt`, `RunManifest.from_dict` v2 dispatch, and typed CLI YAML/encoding/directory refusals.
- A ligand containing chlorine or bromine no longer aborts the DD-199 partial-match fallback of the atom mapper: upper-case element symbols (`CL`, `BR`) were handed to RDKit and are now re-cased first (DD-454).
- The atom mapper no longer takes a name Dock2MD generated itself (`C5`, element plus running index) as evidence of identity; connectivity decides (DD-460, closing DD-455 and DD-458). A correct pose against a reference with interleaved hydrogens is no longer refused, and a constitutional isomer or a pose with exchanged coordinates is no longer reported `complete`. A pair whose geometry yields non-physical bonds (a collapsed ring) is now refused as a different molecule instead of being accepted by name; a metal cluster is still refused (DD-461, open).
- A metal ion that no shipped force field parameterizes is refused at the structure gate instead of being dropped with a log warning (DD-456, NEG-006).
- A missing reference file is a typed refusal (#480), and refusal messages name the ligand (#481).
- GROMACS `md run` on a complex that keeps a metal ion (a catalytic Zn, a Na or Ca site) finished the simulation and then failed at analysis with `Index[n] ... is larger than the number of atoms in the trajectory file` and exit 1, since the trajectory clustering pass was introduced (DD-223, 2026-09-07). The later `trjconv` passes now read a run input cut to the analysed atoms; the same fix applies to the water-retaining trajectory. Output for systems that already worked is bit-identical. A workspace that failed this way is repaired by `md run --resume` (DD-437).
- `rank --config` now applies `binding_requirements` (filter and penalize) and `complex_requirements`. It read only the `ranking:` section and silently ignored them, so a must-contact filter in a rank config did nothing (DD-416, Colab F-37). The requirements name receptor residues, so `rank` needs `--receptor` (or `receptor:` in the config) when one is enabled; the deprecated `eligibility` spelling is refused. Rankings made before this with such a section in the YAML ignored it and need re-ranking.
- `md progress` on an OpenMM workspace exits 1 and says where the run's state is (`md.ledger.csv`, and `sim/<stage>.state.csv` for nvt, npt and production), instead of answering "No stage currently in progress" at exit 0 while the run was going (DD-418, Colab F-38).
- A `dock2md` subprocess that inherits a notebook kernel's `MPLBACKEND=module://matplotlib_inline.backend_inline` no longer dies at the matplotlib import; the CLI uses Agg for that process and says so (DD-419, Colab F-35).
- `run --resume` refuses rows of a compound whose only other row is `failed`, instead of writing them twice (DD-414), and `export-dataset` warns when a pharmacophore query has fewer than three features and names the setting that limits it (DD-417).
- `fingerprint`, `rank` and `export-dataset` read runs made with `poses_per_compound > 1`, and name compounds with no pose 1 (DD-421, DD-423).
- The manifest names the bundle's `md_runs_resolved.csv` relative to the bundle (DD-429).
- The DD-415 pose loader keeps the flattest ring match and loads every pose (DD-425, DD-426; EV-BENCH-273).
- `export-dataset`'s dataset card and USAGE state the measured stopping-point limits (DD-428, DN-039).
- Windows repairs (#450): a pip-installed `.py`-named console script is resolved by its extension-less stem; a recorded `provenance.command_line` is decoded as POSIX on every platform; PDB output is LF-terminated on every platform, so the bytes on disk no longer depend on the OS; a fully-qualified `CHAIN:RESNAME:RESNUM` ligand selector keeps working without PLIP, and its audit then says which exclusions were not assessed (a broken PLIP import still fails).
- A reference molecule with more than one fragment -- a multi-record SDF, or an SDF whose bond block is empty, so benzene came back as six methanes -- is refused when it is read, by `reconstruct-ligand` and every reader that loads a reference, instead of being silently split into separate molecules (DD-431, #449). 95 of the 97 tracked reference molecules are one fragment; the other two are test fixtures. All 1,263 frozen F/G CCD references load identically.
- `prepare-complex` now runs the covalent-distance check the MD path already ran: a ligand heavy atom within 1.15 x covalent radii of a protein heavy atom, with no `LINK` record declaring the bond, is refused instead of being extracted as a free molecule (DD-432, #449). Checked over 627 real ligand residues: every contact under the cut-off was genuinely covalent, and the nearest non-covalent contact was 1.46 A away.
- Complex mode keeps `HETATM` residues bonded into the chain -- selenomethionine above all -- instead of stripping them silently, so `pdb2gmx` refuses them by name where the system cannot represent them (DD-433, #449). `validate-docking` still strips them, and now says it did, because Meeko cannot prepare selenium.
- The NEG-003 negative control expected a `--allow-gaps` flag that never existed; it now expects the `TER` refusal the tool actually gives, and `corpus_version` moves to 0.3.0-draft (DD-434, #449).
- `run --resume` refuses when a compound's summary row and the ranking-state line disagree, naming the compounds, instead of dropping that compound from `final_ranking.csv` with exit 0 after a kill landed between the two writes (DD-435, #449).
- A protocol-v2 run now gets its `PROVENANCE.md`. The renderer read a v1-only field of the v2 manifest and raised, and because the document is written best-effort the run completed with no methods document at all; it now renders every section a v2 run can fill and omits the two v1-shaped sections that have no v2 analog rather than inventing them (DD-328, #454).
- The `0.4.0` release date in this changelog and `CITATION.cff`'s `date-released` was one day early (2026-10-20, the day the release qualification finished); the tag and the release merge commit both say 2026-10-21, and both files now match (#456).
- USAGE and the dataset card now record that the correction of the Pharmit class mismatches was implemented and evaluated and was **not shipped** (`EV-BENCH-272`, DD-424): it failed its frozen specificity criterion, and with it the default export of a realistic one-target set refused. DD-420 and DD-422 carry dated addenda with the numbers, so a reader does not go looking for a fix that is not in the package.
- The MD path reduces protein altlocs to one conformer per atom before either engine reads the receptor -- the conformer `gmx pdb2gmx` itself keeps (blank if present, else A, else first-listed; occupancy is not consulted) -- so a GROMACS run and an OpenMM run of the same complex can no longer simulate different structures in silence. The chosen conformer is named in the log and recorded in the run manifest. The reduction changes no existing system: of the altloc atoms in the repository's PDB files, none are one the two engines' readers disagree on (DD-436).
- A `dock` run killed hard (SIGKILL) before any interaction row was written left an empty `interactions.csv`, and resuming it was refused as a header mismatch. The headers are now flushed when the files are opened (DD-469, issue #514). A run already left in that state still needs a fresh run.
- `dock2md interactions --config`: a path-valued key that is not a path (for example `output.keep_complexes: true`, which `dock2md run` accepts) was a raw `TypeError` from `Path(True)`. It is now refused by name; for `keep_complexes` the message says that, unlike `run`, this key takes only a path or null (issue #509). `null`, `false` and an empty string still mean "not set".
- The alkali-ion strip in docking receptor preparation swallowed an `OSError`; it now logs a warning naming the receptor and the error. The MD receptor derivation logs one altloc line per residue, not one per atom, and the INFO line for a stripped heteroatom residue says that a residue attached to the protein (an N-glycan on asparagine) leaves with its link.
- **`validate-docking`** builds its crystal reference from heavy atoms and no longer rebuilds or checks hydrogens for it (DD-490, issue #582). `1S3V_TQD` and `1XOQ_ROF` were refused before any docking by the hydrogen guard (F-C1) on hydrogens the heavy-atom RMSD never uses; they now return a verdict (`1XOQ_ROF` passes; `1S3V_TQD` fails on ranking, its dock-ligand chemistry contradicting the crystal). The `REF` ligand in `complex_all_poses.pdb` and the figure carries no invented hydrogens. Docked poses are unaffected, and a crystal ligand refused for another reason (stereochemistry, an unmapped atom) still is.
- Receptor preparation repeats Meeko's intermittent hydrogen-placement failure in a fresh process, up to three attempts in all, and repeats no other failure (DD-489, issue #569). Receptors with a cofactor such as FAD were refused by chance in 2 to 25 % of runs; every successful run of a receptor gave identical output.
- Meeko receptor-preparation refusals name the cause first. A hydrogen-placement failure is no longer blamed on a cofactor, and a failed download of a residue definition from rcsb.org is reported as a network problem, not as an unsupported residue (#571, #586, #592; issues #568, #585, #591).
- A MOL2 reference ligand keeps its tetrahedral stereochemistry through coordinate transfer, so an inverted pose is refused instead of accepted at exit 0 (DD-479). An input that leaves stereocentres or double bonds unspecified logs one warning per compound (DD-480). A docking resume refuses when the library names a different compound at a finished index, or is shorter (DD-481).
- Dependency use recorded in worker processes reaches the run's provenance, so `CITATION.txt` and the manifest no longer depend on `--workers` (DD-484).
- A time step beyond 2 fs with constraints other than `all-bonds` is refused when the MD configuration is read, by the rule `md run` already applied (DD-485).
- OpenMM NVT draws its own initial velocities at the target temperature instead of inheriting the zero velocities energy minimisation leaves (DD-488).
- `dock2md doctor` imports `pymol2` instead of only locating it, so a PyMOL that cannot load shows `[OFF]` with a hint (DD-482).
- The SSH backend leaves a leading `~` of `remote_workdir` for the remote shell, so the default no longer creates a directory named `~` (DD-483).
- The ACPYPE probe reads the AmberTools version from the environment that owns ACPYPE and logs the exact reason when it is missing (#565, issue #563).
- Three swallowed parse errors that could change a result now warn or refuse (#566, #590).
- `--score-threshold` help says what `--config` without a gate does (#556); the run-level reliability warning names a broken pose correctly (#546); typed refusals, clearer messages, source-distribution contents and install documentation from the 0.5.0 fresh-install review (#577, #580); documentation corrections for `rank --pose-level-ranking-csv` and the engine thread count (#588).
- **A resume refuses a checkpoint file whose last line is truncated or lacks its newline** (DD-492). Before, a cut final row of the summary, interactions or coordinates CSV, or of `ranking_state.jsonl`, was dropped without a word and the next append was glued onto the fragment, so compounds were lost on the following read at exit 0. **This changes the behaviour DD-058E decision 4 specified (discard the row and carry on): a run killed in the middle of a write can no longer be resumed in place.** The message names the file and its size; start with `--resume never --overwrite` or a new output directory. A run stopped between compounds resumes as before, and nothing is repaired in place.
- `--overwrite` removes the replaced run's `run_manifest.json`, `PROVENANCE.md`, `CITATION.txt`, `final_ranking.csv` and `ranking_state.jsonl` when it starts, so a new run that is interrupted can be resumed instead of being refused as "a completed run" (DD-493).
- **`dock` is recorded as the docking-only run it is** (DD-494). Its manifest says `"command": "dock"`, `run_stage.dock_only` and `interactions_enabled: false` (it said `run` and `true`), and its `PROVENANCE.md` no longer says the compounds were reconstructed and analysed with PLIP; `PROVENANCE.md` also records the engine seed, the exhaustiveness, the poses per compound and whether the run was resumed. `dock` and `run` refuse to resume each other's checkpoints; a checkpoint written by an earlier version is judged by its summary statuses. A `dock` manifest does not load in an older Dock2MD (it has no `dock_only` field).
- Preparing a chunk of ligands that fails part-way removes the temporary `dock2md_run_ligand_*` workspaces it had created instead of leaving them in the temp directory.
- **Tripos MOL2 parsing normalizes substructure residues and preserves formal charges** (DD-495, issues #599/#600, PR #603): `_parse_mol2` normalizes ligand atoms to `LIG`/`L`/`1`, parses `@<TRIPOS>UNITY_ATOM_ATTR` integer formal charges and localized `O.co2` resonance bonds, aligns `load_reference_chemistry`, and guards degenerate all-zero/flat coordinates and `Du` (`*`) dummy atoms with typed errors instead of raw RDKit `RuntimeError`s (`132/132` converter-valid `.mol2`/`.sdf` parity and `12/12` `DD-479` stereo-gate refusals in `EV-BENCH-311`).
- Provenance separates `ACPYPE` (`2023.10.27`) from `AmberTools` (`24.8`) across `run_manifest.json`, `CITATION.txt`, `PROVENANCE.md`, and Methods prose instead of attributing AmberTools's version to ACPYPE (DD-496, issue #602, PR #603).
- Multi-worker `RunEngine` bounds in-flight worker chunks to `workers` and terminates descendants before shutdown on `SIGINT`/abnormal exit, returning `exit 130` (`DOCK2MD_OUTCOME: interrupted`) cleanly instead of blocking behind queued chunks (DD-497, issue #596, PR #603).
- `gmx pdb2gmx` failures hoist the `Fatal error:` headline to line 1 of `PreparationError` so missing-atom and topology failures surface the root cause immediately rather than burying it under banner text (PR #606).
- Truncated and empty docked pose files (`NEG-007`, `.pdb`/`.pdbqt`/`.sdf`/`.mol2`) emit explicit diagnostic `FileParsingError` reasons naming the truncation instead of generic parse failures, and `_parse_structure_block` restores 2-D bond stereochemistry perception matching `MolFromMolBlock(sanitize=True)` (PR #606).
- PDB receptor parsing under `include_hetatm=False` logs a warning when chain-embedded modified polymer `HETATM` residues (such as `MSE` selenomethionine or `SEP`/`TPO`/`PTR`) are stripped, and long inline SMILES strings (>255 chars) no longer raise `OSError` (`ENAMETOOLONG`) during candidate discovery or input hashing (PR #606).
- **Pre-0.5.0 codebase audit fixes (DD-502):** `load_mol2_ligand_library` now routes `@<TRIPOS>UNITY_ATOM_ATTR` and SYBYL `O.co2` records through the DD-495 parser (preventing neutral-radical corruption and kekulization failures); `filter` refuses writing blank-SMILES rows to `.smi` and `load_smi_ligand_library` no longer shifts column-2 compound IDs into SMILES; `reconstruct-ligand` and `prepare-complex --write-ligand` enforce file-existence, auto-detection, suffix pre-validation, and DD-432 covalent admissibility checks; flat `z = 0` MOL2 and `3D`-tagged flat SDFs no longer skip ETKDG embedding or bypass `undefined_stereo: refuse` (DD-500); Quick MD with `--engine openmm` omits GROMACS-only default capabilities; `rank --config` accepts workflow/existing-docking YAMLs (`output.*`, `docking.engine`, `interactions_csv:` mapping) and cleanly refuses `ranking.enabled: false` and non-mapping `ranking:`; altLoc monatomic metals are caught by DD-456/DD-201 gates; MD orchestrators pass resolved auto-detected `ligand_resname`, scan receptor metals in `receptor_and_pose`, and apply DD-456 in `apo`; GNINA `broken_bond_pose` checks inspect the winning physical `MODEL` number; large ligands (>100 atoms) receive unique 4-character PDB hydrogen names; MD config validation refuses deferred `mmpbsa` and `reference_interactions` without `interaction_persistence` before MD; `analysis_workflow_config` enforces strict YAML booleans; `validate-config --kind interactions` runs reference preflight and `--kind workflow` reports `FingerprintDatasetError` cleanly; raw build/Glide/CLI/loader/dataset exceptions emit typed errors; `MANIFEST.in` ships `locks/` and `colab/environment-colab-*.yml`; and `INSTALL.md`, `Dock2MD Getting Started Guide.md`, `USAGE.md`, and `MD_YAML_CAPABILITY_MATRIX.md` match the shipped CLI and DD-498 `steric_clash.policy`.
- **Pre-tag `v0.5.0` RC fixes (DD-505, PR #614, EV-BENCH-317):** PDB `CONECT` audit in `receptor_ligand_extraction.py` disambiguates colliding serial numbers across multi-chain/reset-numbering PDBs by 3D covalent distance instead of raw integer serials (resolving 545 false covalent refusals on Population B `P-tmpl` across both RDKit `2026.03.6` and `2025.09.5`); sdist test `test_colab_notebook_forms.py` skips cleanly when maintainer-only `colab/build_notebook.py` is absent; `prepare-complex --write-ligand` writes properly `$$$$`-terminated `.sdf` output via `Chem.SDWriter` (preventing RDKit property-tag leakage into `mol.GetPropNames()`); standalone `reconstruct-ligand` handles empty `MODEL` blocks in multi-pose `.pdbqt` files without off-by-one pose mapping and shares blank-element coordinate-transfer fallback with complex mode; and `test_acpype_backend` raises its slow-test subprocess timeout from `300s` to `600s`.

### Changed

- The Colab notebook's `md-openmm` tier carries acpype and AmberTools and the `cuda-version` cap (F-33, F-34), and its Stage 5 ranking form can use optional reference ligands (#434).
- The Colab README's Regenerating section records that `RELEASE_REF` must stay `main` and must not be pinned to `v0.4.0`: the tag lacks the F-33/F-34 environment fixes and the post-release package fixes the notebook needs, so pinning it would let Stage 5's ranking silently drop the binding requirements the form writes and could pull a CUDA 13 build on a CUDA 13 runtime (#457).
- **Breaking:** `run` and `dock` refuse a run that defines no docking box (DD-464, issue #502). Give exactly one of `docking.box.center` (with `size`), `autobox_ligand`, `autobox_receptor` or `autobox_residues` (CLI: `--box-center`, `--autobox-ligand`, `--autobox-receptor`, `--autobox-residues`). Dock2MD no longer falls back to a box at the receptor centroid with a 20 Å cube: on eight corpus receptors that box enclosed 367 to 438 receptor atoms (so the DD-256 overlap refusal could not fire) and held the whole crystal ligand in one. This also refuses `docking.box.size` given alone, which used to drop the size and dock in a 20 Å cube, and a box whose modes are all disabled. A configuration that relied on the fallback needs an explicit box. `workflow_minimal.yaml` now ships an active example box (replace its coordinates).
- Every box, explicit ones included, now records `box_provenance` in `run_manifest.json` (`mode: explicit` for a plain center and size). Before, only autobox modes did.
- The flags-only `run` and `dock` report a refused `RunConfig` (for example two box modes) as a usage error, exit 2, and no longer as a traceback.
- **Behaviour change in the shipped workflow templates (DD-465).** `workflow_advanced.yaml` is now `workflow_standard.yaml`, and the earlier, shorter `workflow_standard.yaml` is retired (kept under `docs/archive/templates/`). `dock2md init --template advanced`, which shipped in v0.4.0, now refuses and names `standard`; scripts that pass it must change to `--template standard`. A fresh `init --template standard` resolves to the same configuration as the old `advanced` file; the old short `standard` ranked by docking score alone, so a project started from it with `--template standard` now gets the weighted example ranking instead. `run`, `dock` and `interactions --config` now print one line naming the ranking they will apply (for example `Ranking: weighted_rank_sum over docking_score 0.667, hydrogen_bonds 0.333`), which was previously visible only in the run manifest.
- **Behaviour change (DD-468).** A dock-only run (`interactions.enabled: false`, or `dock`) now writes `final_ranking.csv` when the config has a `ranking:` section on docking-derived metrics such as `docking_score`; before, `interactions.enabled: false` with a `ranking:` section was refused, and `dock --config` printed the ranking recipe and wrote no ranking. `dock --config` with an interaction-derived metric (`hydrogen_bonds` and the like, as in `workflow_standard.yaml`) is now refused by name instead of being ignored; use `run`, or rank on the docking score. `dock --config` with `eligibility` / `binding_requirements` / `complex_requirements` next to a `ranking:` is refused too (the filter would not be applied). `docking_score_per_heavy_atom` is refused in a dock-only run (its atom count needs the reconstructed complex). Resume covers `docked` rows when ranking is active.
- **Behaviour change (DD-471).** `md run` and `md prepare` with `engine: gromacs` refuse, before `gmx pdb2gmx`, a receptor residue name the force field has no building block for (DNA, an iron-sulfur cluster, a lipid, a sugar, a modified residue such as selenomethionine), with a new typed `UnsupportedResidueError` (a `PreparationError`) that names each residue, its kind, the count and the first position. These inputs were refused before, by `pdb2gmx` itself with its own text. The check reads residue names only and refuses nothing when it cannot find GROMACS or the force field; a receptor that `pdb2gmx` builds is meant to pass, and was checked on 15 receptors from earlier runs and 62 constructed cases through the real `pdb2gmx`. `gromacs_backend.py` is part of the prepared-system fingerprint (DD-324), so a workspace prepared by an earlier build is prepared again on `--resume`.
- **Behaviour change (DD-472).** A supported metal ion written under a residue name the receptor filter does not recognise (`ZN2`, `CAL`), and a metal-symbol residue with a blank element column (`MO`), are refused by default under `metal_site.policy` (they were dropped silently); `metal_site.policy: acknowledge` proceeds and records the drop. A CHARMM-style ion name (`SOD`, `POT`) with a blank element column is still dropped without a refusal.
- **Behaviour change (DD-474).** The DD-471 residue check also refuses a protein residue name the force field does not define (`HSD`, `LYSH`, `CYSH` or `NH2` on `amber14sb`; `HID`, `HIE` or `LYN` on the CHARMM36 port) as a "variant name", with the rename to use; plain `HIS` is still accepted. These inputs failed inside `gmx pdb2gmx` before. Checked against the real `pdb2gmx` on 180 constructed cases and 15 stored receptors: none is refused that `pdb2gmx` builds.
- **New option (DD-475).** `heteroatoms: {policy: refuse}` in an MD workflow YAML stops `md run` and `md prepare`, before the receptor is derived from a complex-only input, when any non-water heteroatom residue (a cofactor such as `NAP` or `HEM`, a sugar, a buffer) would be stripped from it; the default `strip` is the behaviour before the key existed and changes nothing (the derived receptor is byte-identical on five corpus deposits). Not limited to Dock2MD's list of 13 named cofactors, which contains no `NAP`. The key is part of the resume fingerprint; a run recorded before it existed still resumes.
- **Message change (DD-476).** When a docked pose is refused at reconstruction because the bonds perceived from it are not the bonds of the reference, and the reference ligand has a ring of 12 or more atoms, the message now names an open macrocycle ring as a likely reason (issue #523). Measured on rapamycin: `dock2md run` already refused such a pose and wrote no complex; only the explanation is new. `dock` does not reconstruct poses and still refuses nothing.
- **Behaviour change (DD-477).** A single-atom `HETATM` CHARMM ion residue (`SOD`, `POT`, `CAL`, `CES`, `LIT`, `RUB`, `BAR`, `ZN2` or `CD2`) with a blank element column now gives its element, so it is refused by default under `metal_site.policy` exactly as the same ion with the element written already was (DD-472); before, it was dropped with only an INFO line. To proceed: rename the residue to the element's standard name (`NA`, `K`, `CA`, ...), remove it, or set `metal_site.policy: acknowledge`. The CHARMM-GUI route itself hands over `ATOM` records with no ions, so it is not affected; no stored structure (0 of 2,440 with `HETATM` records) gains a refusal.
- **New flag (DD-478).** `run` and `dock` with `vina`, `smina` or `gnina` add `broken_bond_pose` to `docking_reliability_flags` (and log one warning) when the representative pose has a bond longer than 2.5 A, which is what a macrocycle ring opened by ligand preparation looks like (issue #523: all 27 default poses of rapamycin were open). Nothing is refused or re-ranked.
- The run-level docking-reliability warning describes a `broken_bond_pose` compound as having a docked pose whose molecule is broken, not as outside the domain where the engine is reliable (DD-478 wording). The text is unchanged when no pose is broken; no flag, column or outcome changes.
- `workflow_standard.yaml` carries `docking_score_per_heavy_atom` as an off-by-default metric block (#575).
- The shipped `model_dataset.yaml` template sets `dataset.pharmacophore: false` by default (matching Experimental status under DD-424/EV-BENCH-272; users opt in with `true`) and includes `dataset.label_id_column: null` (DD-503).
- The GitHub Actions in the three test workflows are pinned to a commit (`actions/checkout`, `conda-incubator/setup-miniconda`), and `tests.yml` and `tests-macos.yml` request a read-only token (`contents: read`), as `tests-full.yml` already did.

## [0.4.0] - 2026-10-21

`0.3.0` was declared during pre-release development and never tagged; `0.4.0` was the first tagged release after `0.3.0-rc.2`. Evidence in the 2026-10 release qualification was gathered before most of the fixes below.

### Read this first

- **Ligand hydrogens in a complex built from a docked pose before this release may sit on the wrong face of a stereocentre.** This covers `build`, `run`, `dock` and `interactions --mode md`, and an MD input of a PDBQT pose with a companion reference. Results that depend on hydrogen positions may be affected until the complex is rebuilt: hydrogen-bond contacts that use a donor hydrogen, and any MD started from such a complex. The size of the effect on fingerprints was not measured. Heavy-atom results (pose RMSD, docking scores, rankings) are unaffected. Complexes built from a crystal or other experimental pose through `md run` place their hydrogens another way and are not affected (DD-375).
- **A workspace written by an earlier version will not `--resume` under this one.** The resume check compares the version string exactly.
- **`dock2md run` now exits 1 when every compound it processed failed**, and several configurations that used to run are refused when the config is read (a numeric `protocol:` value out of range, a `multiple_ligands` field that cannot be placed, flags `interactions --config` ignores). `md run` without `--resume` now refuses a workspace whose ledger already records a completed stage, where it used to delete that ledger and start over (continue with `--resume`, use a new workspace, or delete the ledger on purpose; `md batch` on an existing root needs `--resume` likewise). A script that relied on the old exit code or on the silent acceptance will notice.

### Added

- `dock2md export-dataset`: a read-only command that joins a finished interaction dataset, and optionally `chembl retrieve`'s metadata, into one model-ready folder (compounds table, binary and graded feature matrices, typed 3D pharmacophore points, checksummed manifest and dataset card) (DD-362). `--md-runs` accepts a folder of MD runs and matches each run to its docked pose by the complex's SHA-256 (DD-401); `--config export_dataset.yaml` takes the command's flags as keys (DD-402); a ligand file with no compound is refused instead of giving a traceback or an empty success (DD-405); the dataset records `md_simulated` and the card carries three interpretation statements (DD-407).
- `model_dataset.yaml`: one dedicated template from the input files to the model-ready dataset, with MD as one run per replica so that more replicas add runs (DD-404, DD-406).
- `interactions.coordinates.csv`: PLIP's 3D point on each side of every interaction, one row per `interactions.csv` row in the same order, in the analysed complex's frame. `interactions.csv` itself is unchanged (DD-361).

### Fixed

- `chembl retrieve` with `inactivity.enabled`: when the inactives query fails (HTTP 500, timeout), the error now says how many activity records had been retrieved for the actives, that nothing was written and they are lost, that `activity.pchembl.minimum` does not shorten that query, and that `inactivity.enabled: false` retrieves the actives alone. The run stays all-or-nothing, because under `discordant: exclude_from_both` the actives depend on the inactives data (DD-412).
- `md batch` and `validate-config` refuse a `multiple_ligands` entry that carries a field the `md_setup`'s input mode cannot place (a `protein:`/`docked_ligand:` entry over a complex-mode `md_setup`, a mistyped key). Before, the field was dropped without a word and the batch simulated the `md_setup`'s own system under the entry's name; an entry that names no system file is refused for the same reason (DD-363).
- A numeric `protocol:` value that is not a number, is not finite, or is out of range is refused when the config is read. `production_length_ns: -1.0` used to pass `validate-config` and generate a negative step count, which `mdrun` reads as unlimited, so the run continued until killed; `timestep_fs: 0` and `"ten"` failed with a raw traceback after the system was built (DD-364).
- `dock --config` and `run --config` honour the YAML's `ligand_preparation.embedding_seed`. The `--embedding-seed` flag's default of 42 overrode it, so a YAML seed of 7 ran with 42 and the manifest recorded 42 (DD-365).
- `interactions --config` refuses `-o`, `--run-manifest`, `--include-hetatm`, `--pose`, `--engine` and the other flags it does not read, with exit 2 and one message, whether or not the value equals the parser's default. They used to be dropped, so the CSV was written to the YAML's path and the YAML's poses were analysed while the command line said otherwise (DD-366).
- The OpenFF route's MD analysis no longer stops with `PLIP reported 1 binding site(s) but none for the ligand residue 'MOL0'`. The ligand-site check compared the four-character topology name with PLIP's three-character PDB name (DD-367).
- A ligand reference with two-dimensional coordinates (every z = 0) is refused when it is read. It used to give ligand hydrogens 1.3 to 1.4 A from non-parent heavy atoms and an inverted stereo parity in `prepare-complex`, with exit 0 (DD-368).
- `md run --resume` on OpenMM no longer duplicates trajectory frames and state rows. After a kill past two checkpoints the resume exited 0 with a 42-frame trajectory for a 40-frame plan and a state table whose steps repeated; the files are now cut back to the checkpoint before appending, and a stage whose output does not match its plan fails (DD-371).
- `build --mode md` and the other docking-pose reconstructions no longer write ligand hydrogens on the wrong face. The hydrogens kept the reference conformer's coordinates while the heavy atoms moved to the pose, so on nine of nine docked ritonavir poses one to three of four stereocentres had the hydrogen inside the heavy-atom tripod, with exit 0. They are now rebuilt from the pose, and a hydrogen closer than 1.6 A to a heavy atom it is not bonded to is refused. Poses built before this change should be rebuilt (DD-375).
- MD interaction analysis refuses a trajectory in which more than one PLIP binding site carries the ligand's residue name, instead of summing them into one fingerprint (an OpenFF `MOL0` read by PLIP as `MOL` next to a receptor residue `MOL`) (DD-376).
- The "No production trajectory found" error says the stage is recorded as completed and names both causes (file removed or moved after the run, or no `trajectory_interval_ps`). It used to blame the setting alone after `--resume` skipped a stage whose `.xtc` had been deleted (DD-377).
- `dock2md run` ends with an error, after writing every output, when every compound it processed failed. It used to exit 0 with "0 ranked", so `run && next_stage` advanced on a run that produced nothing. A run whose compounds were all filtered or gated, and a resumed run, are not refused (DD-372).
- A matplotlib backend that cannot be used no longer aborts an `md run` after the simulation and analysis have finished; the figures are skipped with a warning (DD-373).
- The log line printed when the receptor is derived from a complex no longer reads as the docked ligand being dropped (DD-374).
- `fingerprint` and `export-dataset` no longer refuse every `run` dataset that holds a failed or filtered compound; `run` writes a blank pose for a compound that never docked and it was read as a malformed integer (DD-369).
- After `run --resume`, every reader of `interactions.summary.csv` (`fingerprint`, `rank`, `screen`, `export-dataset`) counted a compound that failed and then docked as failed too, and one that failed twice twice, so the dataset card said `failed: 17` where 11 had failed. A `failed` row is dropped when a later row for the same compound and pose exists; matrices and rankings were already right (DD-378).
- A production run shorter than two trajectory intervals is refused when the configuration is read, on both engines, and a production trajectory with fewer than two frames is refused at analysis. OpenMM used to leave a 0-byte `production.dcd` for a production shorter than one interval, mark every stage `completed`, and fail in analysis with a message that named neither setting (DD-356).
- A chain-qualified residue that does not exist in the receptor (for example `H:TRP60` on a receptor whose residue 60 is a leucine) is refused at configuration load, including inside a ranking metric, and the fingerprint residue filters warn. Before this the metric silently matched nothing and every compound scored zero (DD-353).
- `docking.box.autobox_residues` accepts a coded residue such as `H:60D` through the YAML and CLI resolver, and a digit-leading residue name parses (DD-352 follow-up).
- OpenMM, CHARMM-GUI route (experimental): a receptor split by `TER` at a gap now prepares. The new C-termini receive the terminal oxygen the other routes already add, they are recorded in `terminal_caps.json`, and the refusals on this route name CHARMM36 and the file to edit (DD-360).
- A docking pose that has all its heavy atoms but is not the reference molecule is refused with a message that says so, instead of "Missing docking heavy atoms" followed by every atom name (DD-379).
- `dock2md box` and the receptor-ligand candidate list no longer count explicit hydrogens as heavy atoms (rapamycin in 1FKB: 68, now 65). The box is unchanged (DD-380).
- `environment-docking.yml` installs `spyrmsd`, which `validate-docking` needs, and `dock2md doctor --profile docking` checks for it (DD-381).
- `md batch` builds every item before it runs the first, and `validate-config --kind md-batch` does the same: a bad value inside a `parameter_sweep` run or a `custom_per_run_settings` item is reported as `item #N 'id': ...` ahead of time, instead of stopping the batch at that item after the earlier ones had run (DD-382).
- `dock2md validate-config` accepts the existing-docking YAML of `interactions --config` (`--kind interactions`, detected automatically), and no longer reports a filtering, ChEMBL or execution-profile file as a workflow file with unknown keys; it names the file type and the command that checks it (DD-383).
- The source distribution now carries `CHANGELOG.md`, `CITATION.cff`, `THIRD_PARTY_LICENSES.md`, the environment files, `examples/`, `docs/` and the whole test suite (it held two test files and none of these), and the wheel's licence metadata includes `THIRD_PARTY_LICENSES.md`. The README and quickstart say `examples/` is not in the wheel (DD-386).
- The documentation names every command and long option (`doctor`, `md prepare`, `md plot`, `md progress`, `box`, `detect-ligand`, `prepare-complex`, `expand-assembly`, `reconstruct-ligand`, `chembl` and about 26 options were missing), the README lists the 23 commands and the right test command, `run` and `dock` are documented as not seeding the docking engine, and a resume after only `mdrun` was killed is documented as restarting the stage from step 0 (DD-387).
- `PROVENANCE.md` no longer leaves its Configuration heading empty on an MD run: it says where the run's effective `.mdp` values and starting configuration are recorded (DD-389).
- A GROMACS stage is recorded `completed` only if the files it should leave (`.gro`, `.log`, `.edr`, the `.cpt` checkpoint, and the compressed trajectory when its `.mdp` writes one) exist and are not empty; otherwise it is recorded `failed`. A `--resume` with stages left refuses, before running any command, when the files the next stage starts from are gone. Nothing in the generated `.mdp`, topology or command lines changes (DD-391).
- **Behaviour change:** `md run` without `--resume` now refuses a workspace whose ledger already records a completed stage, where it used to delete the ledger and start over without a word. Continue the run with `--resume`, use a new `output.workspace`, or delete `md.ledger.csv` and `md.ledger.run_provenance.json` in the workspace to start over on purpose (DD-392).
- The MD run manifest and `PROVENANCE.md` record a SHA-256 for each input file the run was given (the complex, the reference ligand, the receptor and CGenFF files where they apply), not only for the receptor Dock2MD derives from the complex (DD-393).
- A `SIGTERM` to the main process of `dock2md run` / `dock` now ends its worker processes and the docking-engine processes they started, then exits 143, instead of leaving them running after the main process had gone (DD-394).
- With `workers > 1`, `run` and `dock` no longer hand each worker a block of 32 compounds that returns nothing until all 32 are docked: in the default case the block shrinks so every worker gets about four, which keeps all workers busy, brings the first rows (and the resume checkpoint) forward, and stops one slow compound holding 31 finished ones. On 24 ligands and 4 workers the run went from one docking process at a time and no output until the end (215 s) to four at a time and first rows at 47 s (157 s). An explicit `--prepare-batch-size` is unchanged (DD-395).
- `md run --resume` continues a stage whose `mdrun` was killed by a signal (an out-of-memory kill, `SIGKILL`) from the stage's own checkpoint, as it already did when `dock2md` itself was killed, instead of restarting the stage from step 0 and ignoring the checkpoint. A failure `mdrun` reports itself, including its graceful stop after `SIGTERM`, still restarts the stage (DD-396).
- The error printed when every compound of a `run` fails now says the run is recorded as complete and that running it again after fixing the cause needs `--overwrite` (DD-397).
- Test-only: the MD template tests now run against an installed wheel instead of skipping, and a slow test builds the wheel and checks its templates, MDP templates and licence files (DD-398).
- `dock2md doctor` also lists the optional tools a single feature needs (scipy, matplotlib, parmed, admet_ai, pymol2, ssh, sbatch), shown as `OK` or `OFF` and never affecting the exit code (DD-400).
- `dock --config` and `run --config` refuse a lone `--autobox-receptor-ligand` (without `--autobox-receptor`), with exit 2. It used to be dropped, so the run docked into the receptor-centroid box and exited 0. Flags only, the same input is now a clean parser error instead of a traceback. To name the ligand in a YAML, use `docking.box.autobox_receptor.ligand` (DD-408).
- `dock` and `run` check `--autobox-receptor-ligand` when the command line is read. A malformed qualified selector (`A:SB2`) without `--config` used to reach the engine and fail there with exit 1; an empty or blank value failed at run time under the YAML key's name. Both are now exit 2 naming the flag (DD-410).
- A flat `docking.box.autobox_receptor_ligand` without an enabled `autobox_receptor` is refused at config load. It used to be dropped silently: `validate-config` said OK and docking used the default box. The nested `enabled: false` parked form is unchanged (DD-411).
- `dock2md_version` in the run records is the version of the source tree that runs, not of the last editable install (DD-399).

### Known issues

Found by the 2026-10 release qualification; reproductions are in its report. None gives a wrong scientific result without another failure first.

- A failure `mdrun` reports itself restarts its stage from step 0 on `--resume`, including its graceful stop after a `SIGTERM` (exit 1, which cannot be told from an error); only a stage whose `mdrun` was killed by a signal, or whose `dock2md` was killed, continues from its checkpoint (DD-396). A `--resume` of a stage whose `mdrun` had already reached its last step but was killed before writing the final coordinates fails that stage instead of recording it completed (a window of milliseconds; DD-391).
- `run` and `dock` do not seed the docking engine, so two identical runs can give different poses and scores (documented, DD-387).
- `run` with `workers > 1` still starts each docking engine with `cpu_count // workers` cores for the whole run, so cores freed as the last compounds finish are not handed to the engines still running (DD-395 shortened that tail). Results are still applied in candidate order, so a compound that finishes behind an unfinished one is held unsaved, lost if the run is killed, and docked again on resume (F-R6). An interrupted run resumes the compounds it had not finished, a chunk at a time. With `docking.timeout` set, the batched ligand preparation shares one time budget across a chunk, so a ligand close to the timeout can pass in a large chunk and fail alone.
- An all-failed `run` is still recorded as complete; the error now says so and that running it again needs `--overwrite` (DD-397).
- OpenMM and Protocol v2 are experimental. gnina, Glide, GOLD, SSH and SLURM execution were not qualified. CHARMM-GUI and CGenFF are workstation-only. The OpenMM kill-and-resume case was re-run on CUDA (Colab T4) after DD-371: 40 frames, 40 strictly increasing state rows, `Platform: CUDA`.
- Reported but not changed: `prepare-complex --ligand-resname FOL` accepts a ligand the BioLiP artifact list excludes, while `box --ligand-resname FOL` refuses and asks for `CHAIN:RESNAME:RESNUM` (its error says so); the negative-control runner executes 4 of the 11 corpus cases (NEG-007 to NEG-010); of the other 7, `validation/corpus.yaml` declares four current limitations, one future work and two partially supported; residues sharing a three-character prefix are refused when two PLIP sites match the ligand name (DD-376); `seed: 42.0` is refused as a non-integer.

## [0.3.0] - 2026-10-08

> Declared during pre-release development, never tagged.

### Read this first: OpenMM results from before this release are not comparable with results after it

An OpenMM run's non-bonded cutoff is now the force field's own (1.2 nm for GAFF2, CGenFF and CHARMM; 0.9 nm for OpenFF) instead of a fixed 1.0 nm, and the cutoff in effect is recorded in the manifest and `PROVENANCE.md`. This changes every OpenMM result, so earlier and later runs are a different protocol and must not be pooled; re-run them, or label them by cutoff. GROMACS runs are unchanged. The full entry is the bullet headed **Behaviour change that moves every OpenMM result** under *Fixed* below (DD-330).

### Added

- `dock2md md run` and `dock2md md prepare` now take `--quiet`. They were the two longest-running, most verbose commands in the package and the only ones a user is likely to tee to a file for a multi-day job, and they were the ones without the flag. It suppresses the per-stage progress lines and INFO messages; warnings, errors and the run's manifest/report/figures/provenance paths are always printed. Measured on a real GROMACS run: 10 lines of stderr down to 1 (DD-338).
- `dock2md validate-config --kind` accepts `md-batch`, and `auto` now recognises it. An MD-batch YAML (`multiple_ligands`, `multiple_simulations`, `parameter_sweep` or `custom_per_run_settings`) was a third kind the command had no name for, so every one of them — including the shipped `md_batch.yaml` — was rejected by all three previous kinds, although `md batch` parsed the same file. It is now checked with the same load-only call `md batch` makes first (DD-336).

### Fixed
- The documentation of Protocol v2 now reports the evaluated DD-151 campaign (DD-348, `EV-BENCH-247`): one system of five supports v2, one reads worse, three do not meet the threshold for either reading, so v2's benefit is not shown and v1 remains the default. It previously said the campaign had not been evaluated.
- **Behaviour change:** `docking.box.autobox_residues` now identifies a residue by its number and its PDB insertion code together (DD-352). `H:60` is the residue numbered 60 with a blank code; `H:TRP60D` and `H:60D` name residue 60 with code D. Before this, a bare number on a receptor with insertion codes silently enclosed every residue sharing it (thrombin's `H:60` enclosed ten residues), and a coded residue could not be named at all. A receptor without insertion codes is unaffected, and no recorded run used the mode.
- PLIP no longer merges insertion-coded residues into residue number 0. PLIP reads a copy of the complex with collision-free numbers and the real number and insertion code are restored on the way out, so thrombin's `60D` is `60D` in `protein_resnum` and in the feature key `H:TRP60D:hydrophobic` (DD-351). A fingerprint or ranking made earlier on a receptor with insertion codes may differ; the frozen thrombin dataset is untouched and a superseding one sits beside it.
- The `water_site` analysis capability can now be enabled from a YAML file. It could not on either engine: enabling the capability alone was refused for lacking an `analysis.water_site` block, and writing the block the error asked for was refused as an unknown key. The block (`reference`, optional `site_atoms` and `cutoff_nm`) is now accepted and checked — an unknown key, a non-string selection or a non-positive cutoff is refused when the file is read. `engine: openmm` refuses the capability at read time, because it is built from GROMACS's production `.tpr` and `.xtc`, which an OpenMM run does not write; no previously loading config changes, since every config naming it was refused before. A real end-to-end run of the capability has still not been exercised (DD-346).
- `protocol.seed` is now documented as what it is: it fixes the initial velocities, not the run. Two GROMACS runs with the same seed differ, because the stochastic thermostat/barostat is seeded by `ld-seed`, which Dock2MD leaves at `-1` (randomized per run); the documents said the seed made a run reproducible. `ld-seed` is now one of the effective parameters recorded in `run_manifest.json` and `PROVENANCE.md`, beside `gen-seed`. No behaviour changes; the value GROMACS actually drew is not captured (DD-347).
- MDAnalysis's `WARNING: netCDF4 is not available. Writing AMBER ncdf files will be slow.` no longer appears on any command. It is logged once, at import, on a child logger, so it was printed on every MD run on either engine and — after `--quiet` arrived — was the only line a quiet GROMACS run wrote to stderr. Dock2MD never writes AMBER ncdf files, so nothing could be done about it. That one message is dropped and nothing else is: other MDAnalysis warnings, and the logger's level, are untouched. A quiet GROMACS `md run` now prints nothing to stderr (DD-342).
- MDAnalysis's `DCDReader currently makes independent timesteps ...` deprecation notice no longer appears. Every single-chain apo OpenMM run printed it, `--quiet` did not stop it, and it announces a 3.0 change Dock2MD does not depend on. Matched by text and category, so no other `DeprecationWarning` is affected. The `PDB file is missing resid information` warning that OpenMM runs also print is deliberately **kept**: it is the only visible sign of a known issue in OpenMM's `system.pdb` that is under review (DD-345).
- **Behaviour change:** an `md run`'s `Dependencies used: ... (full citation list: ...)` line is now printed on **stdout**, not logged to stderr, matching `interactions` and `screen` (DD-334). It is emitted once, unchanged in wording, and — like the manifest and provenance paths printed beside it — it is **not** suppressed by `--quiet`. A script that read it from stderr should read stdout. `md batch` runs the same code once per item, so a batch prints the line once per item on stdout, and has no `--quiet` to silence it (DD-343).
- A bad `md batch` configuration no longer prints a Python traceback. `BatchConfigError` was a plain `ValueError`, so the handler that reports every other config error as a single clean line did not recognise it and the error came out as eight stack frames above an already-complete message (DD-337).
- `screen` no longer restates every failed compound. Its stage-2 fingerprint step repeated the identifier, pose, stage and message that stage 1 had already logged, so each failure was reported three times in one command. A standalone `dock2md fingerprint` run still reports them — there they are the only report — and the count line and `interactions.summary.csv` are unchanged either way (DD-340).
- `batch` no longer repeats one skip reason once per compound. Fourteen compounds skipped because no `-l/--ligand-dir` was given produced 32 lines of output for a single cause: the recorded reason embedded each compound's own identifier, so the end-of-run summary could not tell they shared one. The summary now prints each distinct cause once followed by the affected names (32 lines down to 20), while the live per-compound warnings keep the exact `.sdf`/`.mol2` filenames that make them actionable (DD-341).
- The warning printed when a reference ligand cannot be mapped onto a docking pose now says what happened and what to check, instead of citing a design decision. It named a DD number, an internal gate and two internal strategy numbers, and argued why the check exists; it now reports that mapping failed and that no looser match was tried, carries the measured reason, and suggests checking `--ligand`/`--ligand-dir` *if* the two should be the same molecule — the reasons reaching this line include connectivity-perception failures, which a wrong file does not explain. The recorded reason in `interactions.summary.csv` keeps its `Heavy-atom count differs` wording (DD-339).
- **Behaviour change:** `interactions` now exits 1 when every compound/pose it processed failed, instead of exiting 0 with an interactions CSV holding nothing but its header row. The failures were recorded correctly in the summary CSV as `status=failed` and logged, but only at `WARNING` — the level `--quiet` suppresses — so `dock2md interactions ... && next_stage` advanced to the next stage on total failure with nothing to show for it. `batch` has refused the same condition since DD-263. Partial success is still exit 0, a compound that legitimately found no interactions still counts as a result, and every file the run would have written (both CSVs, a `--run-manifest`, a finalized ranking) is still written before the refusal, so the detailed record survives. A wholly-failed `screen` now fails at its interactions stage rather than at the fingerprint stage that inherited the empty dataset (DD-331).
- A compound that fails inside `batch` is now reported as a one-line message instead of a full Python traceback. Fourteen failing compounds produced 368 lines of stderr and 14 stack traces, each frame repeating the absolute install path, for what are ordinary input conditions (a reference ligand missing heavy atoms); the same run now produces 144 lines and no traceback, with the missing atoms named on the error line itself. An *unexpected* error inside the batch worker still prints its traceback, because there it is the diagnostic. `batch --quiet` on a failing batch no longer emits traceback frames (DD-332).
- PLIP's own progress logging no longer reaches the user from `interactions`, `screen` or `run`. PLIP logs eight lines per compound at `INFO` ("PDB structure successfully read", "analyzing one ligand", "binding site atoms in vicinity", and so on) against five of Dock2MD's own, which is roughly 4000 lines of third-party internals on a 500-compound screen. One of them announced a protonated structure written inside a temporary directory the run then deleted, so it named a file that no longer existed and changed name on every run. `md run` has suppressed these since DD-068; the suppression now applies wherever PLIP is invoked. Analysis results are unchanged — the interactions and summary CSVs are byte-identical (DD-333).
- A successful `screen` no longer prints its `Dependencies used (please cite)` line twice, and `screen --run-manifest` no longer prints it four times across stdout and stderr. The stage-1 interactions engine was printing the summary that `screen` prints itself once every stage is done, and both run-manifest code paths emitted the same string through both the logger and `print`. The notice is now emitted once, on stdout. A standalone `interactions` run is unchanged (DD-334).
- `validate-config --quiet` now does something. It was declared as "Suppress INFO-level log messages", but the command emits no log records at all and never read the flag, so its output was byte-identical with and without it. It now suppresses the `OK: ... is a valid ... config.` line and leaves warnings, errors and the exit code alone, which is what a script wants from it (DD-335).
- `md run --resume` now checks the new invocation against the run it continues before it prepares anything, and compares the engine, the `solvation` values and the scientific `openmm.*` values as well as the protocol. A 0.9 to 1.5 nm box-margin change on a finished GROMACS run used to exit 0 and regenerate a manifest and methods paragraph describing a system that was never simulated, a refused resume still replaced `prep/`, and an engine switch failed with a message about the plan. The refusal now lists what differs. Records written by earlier versions stay resumable: a key they do not hold is not compared (DD-325).
- `md run --resume` also compares the ligand source and chemistry basis, the OpenFF, CGenFF and CHARMM-GUI inputs and `metal_site.policy`, and refuses a resume that switches between one replica and several (a one-replica resume of a multi-replica run, or the reverse, used to find no record and start a fresh run beside the old one). A change of replica count within a multi-replica run is still accepted, and so is a workspace that holds records of both layouts. Records written by earlier versions stay resumable (DD-329).
- GROMACS `md run --resume`, `md prepare` and a re-run into an existing workspace now reuse the prepared system of an earlier preparation of identical inputs instead of rebuilding it. `gmx genion` places the neutralizing ion at a random water, so a resume used to replace `prep/system_ions.gro` under a finished trajectory (the trajectory stayed valid; the system on disk was no longer the one simulated). The backend records the system in `prep/prepared.json` (a new file in every GROMACS run's `prep/`) and regenerates whenever the receptor, the ligand's files or their paths, the force-field family or its directory override, the solvation, the GROMACS or dock2md version or the source of the preparation modules differ, or any recorded file changed. A fresh run into a workspace that already holds a matching record reuses it too: a new, independent system for the same inputs needs a new workspace or the removal of `prep/prepared.json` (DD-324).
- A resumed GROMACS run now describes all of its stages. Each completed stage writes what it captured while it ran (effective `.mdp`, equilibration evidence, commands and wall times) to `stage_records/<stage>.json`, and `md run --resume` reads the record of every stage it skips back, so the manifest and `PROVENANCE.md` no longer lose the parameter table, the equilibration evidence, the commands and the wall times of the stages that invocation did not run. A stage with no usable record is named as not restored in the run's documents when at least one other stage was restored; a resume that restores nothing (a run made before this change, or OpenMM) keeps the earlier disclosure that the tables cover only the stages that invocation ran. The "Stage status" list of a resumed document is in run order, not in the iteration order of a set (DD-327).
- **Behaviour change:** `engine: openmm` now refuses, when the config is read, a non-default value of `protocol.tcoupl`, `pcoupl`, `pcoupltype` and `protocol.advanced.tau_t_ps`, `tau_p_ps`, `compressibility_bar`, `emtol_kj_mol_nm` and `energy_output_interval_ps`. OpenMM never read them (it uses a Langevin thermostat, an isotropic Monte Carlo barostat and its own minimiser tolerance), so a config that set one ran as if it had not; the defaults the shipped templates declare still load, and `engine: gromacs` is unchanged. An OpenMM run's `PROVENANCE.md` no longer lists `tcoupl` and `pcoupl` as "preserved as declared"; its manifest's `execution.realization` and a "Coupling (OpenMM)" line state the integrator, friction, barostat and minimiser that ran (DD-322).
- **Behaviour change that moves every OpenMM result:** an OpenMM run's non-bonded cutoff is now the force field's own (GAFF2, CGenFF and CHARMM 1.2 nm, OpenFF 0.9 nm; the values `engine: gromacs` has always used) unless `protocol.advanced.cutoff_nm` is declared. OpenMM built every system at 1.0 nm whatever the force field and recorded no cutoff; DD-136 measured, under GROMACS, 1.0 nm destroying a catalytic hydrogen bond on VAL-006 that 1.2 nm keeps. The cutoff in effect and its source are recorded in the manifest's `execution.realization` and in a "Non-bonded (OpenMM)" line of `PROVENANCE.md`. A workspace prepared before this change prepares again (its fingerprint holds the cutoff); `md run --resume` of an OpenMM run started before it is refused with the cutoff it was built at (declare `protocol.advanced.cutoff_nm: 1.0` to carry on) instead of regenerating the system under the trajectory; and OpenMM results from before it are of a different protocol from results after it: do not pool them. The van der Waals treatment (no switching function, dispersion correction on) still differs from GROMACS's per force field (DD-330).
- A resumed `md run` says so: `run_manifest.json` gets a `resume` record (stages reused and executed) and `PROVENANCE.md` a "Resumed run" section, because after `--resume` the effective-parameters table, commands, wall times and equilibration evidence cover only the stages that invocation ran. Runs that were not resumed are unchanged (DD-327, option b; restoring the content is not done).
- In a multi-replica run, each replica's `md.ledger.run_provenance.json` now records that replica's own seed instead of only the declared one (DD-326).
- The `CITATION.txt`, methods paragraph and `PROVENANCE.md` of an `engine: openmm` run now name OpenMM (with https://openmm.org/) instead of GROMACS. The engine was inferred from `gromacs_version`, which the OpenMM backend fills with its own version string; it is now read from the manifest's `md_stage.execution["engine"]`, and the version is printed without the doubled `openmm` prefix. GROMACS output is unchanged (DD-321).
- `engine: openmm` analysis of a single-chain complex no longer reads the ligand from a different periodic image than the protein. DD-308 re-imaged only multi-chain proteins, but the ligand is its own molecule, so a ligand wrapped across the box gave a ligand COM displacement of 8.4 nm on VAL-015 (second-half mean, 4.5 nm over the whole run; GROMACS 0.066 nm) with exit 0; it is now placed at its minimum image whenever the system has a ligand and a protein chain to place it against (DD-315).
- `engine: gromacs` now refuses a receptor whose chain has missing residues (`REMARK 465`) instead of letting `gmx pdb2gmx` bridge the gap with a stretched peptide bond and exit 0 (DD-311, as OpenMM already did under DD-303). The message names the chain, the residues and the distance. **A receptor that used to run with a gap now stops**: complete the loop with a modelling tool, or give each fragment its own chain (a `TER` record between them). Two corpus systems are affected: VAL-010 (4EY7, two gaps) and VAL-011 (1OYT, one gap).
- `engine: openmm` analysis of a multi-chain protein no longer reads chains and ligand from different periodic images. OpenMM wraps each chain as its own
  molecule, so a dimer was split (VAL-006: RMSD 3.23 nm against GROMACS' 0.125 nm, exit 0); the chains and ligand are now placed at their minimum images first (DD-308).
- `engine: openmm` reuses a prepared system that already exists for identical inputs. `md run --resume` re-ran preparation, and because OpenMM's
  `Modeller` is not deterministic it replaced `prep/system.pdb` and `system.xml` under a finished trajectory (DD-306). Preparation itself is still not deterministic.
- `engine: openmm` analysis no longer fails after a completed simulation when the ligand is one the input detector excludes (FOL in VAL-004): the ligand
  is now identified in the system the backend built, not re-detected with the BioLiP-based detector (DD-305).
- OpenMM preparation no longer crashes on a receptor whose C-terminus has no `OXT`, as in many RCSB deposits (3HTB, 1IEP, 4EY7).
  It adds the terminal oxygen, logs it and records it in `prep/terminal_caps.json` (DD-299). GROMACS already handled these files.
- `force_field.charmm36.ff_dir: null` no longer fails config load on `engine: openmm` CHARMM-GUI routes; it now equals omission, as the
  template's other optional keys already did (DD-300). GROMACS still requires `ff_dir`.
- `engine: openmm` now honours `protocol.constraints` and `protocol.advanced.cutoff_nm`. Both were silently ignored, so `constraints: all-bonds` with a
  4 fs timestep ran with X-H constraints only (DD-301). The default 1.0 nm cutoff is unchanged.
- `engine: openmm` refuses a receptor with missing atoms (`REMARK 470`) with the chain and residue named, instead of crashing with OpenMM's
  raw "No template found" `ValueError` and traceback (DD-302). The check still runs after ligand parameterisation.
- `engine: openmm` refuses a receptor with a missing-residue gap (`REMARK 465`) instead of silently bridging it with a stretched peptide
  bond that started the simulation under about 3e5 kJ/mol of strain (DD-303). GROMACS is unchanged (DD-154). Corpus VAL-010 and VAL-011 have gaps.
- `dock2md doctor` now creates a real OpenMM GPU context on a CUDA/HIP host and reports a registered-but-unusable platform, with the fix
  (DD-304). The shipped md-openmm environment can resolve a CUDA toolkit newer than the driver, which `doctor` previously did not notice.

## [0.3.0-rc.2] - 2026-10-02

### Fixed

- Colab notebook: `md-gromacs` now installs on a fresh Colab GPU runtime. The Colab setup leaves `cuda-version 13.*`
  pinned when the driver reports CUDA 13, which GROMACS' CUDA 12.9 build cannot satisfy, so the solve failed even on a first
  install. The notebook now drops that one pin for `md-gromacs`. Found by running the release path on a fresh runtime;
  `v0.3.0-rc.1` carries the notebook without this fix. No package code changes.

## [0.3.0-rc.1] - 2026-10-02

A pre-release: the first version tag since 0.2.0, and the version the Colab notebook installs. GROMACS is the reference
MD engine; OpenMM is supported as a compatibility check and has been validated less (no real OpenMM-versus-GROMACS
comparison after DD-267 is recorded; the earlier one, EV-MD-029, is marked confounded). Several `dock` and `run` output
paths changed (below), so scripts that read retained outputs need updating.

### Added

- `colab/`: the Dock2MD Colab notebook, a generator (`colab/build_notebook.py`), three Colab environment files and
  `colab/FINDINGS.md`, the package defects found while building it with the PRs that fixed them. The release notebook
  installs this tag; it takes a receptor and ligand library (or one complex, or a ChEMBL target) through filtering,
  docking, redocking validation, complexes, interactions and ranking, and MD.
- `run`/`dock` with vina, smina or gnina flag ligands outside the domain where
  Vina is reliable -- more than 10 active torsions (`flexible_ligand`), more than
  32 (`outside_benchmarked_torsions`), or longer than the search box
  (`ligand_exceeds_box`) -- in new `torsdof`, `ligand_span_a` and
  `docking_reliability_flags` columns of `interactions.summary.csv`, with one
  aggregated warning and `docking_reliability_flag_counts` in the run manifest.
  Diagnostic only: nothing is refused or changed (DD-298).
- `CITATION.cff` — machine-readable citation metadata for Dock2MD.
- `dock2md doctor` and `dock2md --version` — read-only environment diagnostics and version reporting.

### Changed

- A malformed `docking.box.autobox_receptor_ligand` (YAML, either form, or
  `--autobox-receptor-ligand`) and MD `ligand.resname` is now refused when the
  configuration is read, so `validate-config` no longer certifies a selector
  such as `A:SB2` that fails at run time. The two parsers of the qualified
  selector now share one grammar (`ligand_selector.py`); the MD-side one
  previously read `A:1:x:y` as `A:1` (DD-295).
- **Retained outputs are one folder per kind of file, every compound's files
  side by side** (DD-294, DD-296, DD-297). `complexes/` holds
  `<id>_pose<N>_complex.pdb`, `poses/` the `<id>_out.pdbqt` poses, `ligands/`
  the `<id>.sdf` 3-D structures and `docking_inputs/` what the engine was
  given; the per-run files, the prepared receptor included, stay in the main
  folder. There are no per-compound sub-folders and no `<index>_`
  prefix. Compounds whose names would collide (duplicate identifiers,
  identifiers differing only in case, identifiers that become equal once made
  file-safe) all get `__<position>`; a library that still collides is refused.
  Replaces `raw_docking/` and `prepared_inputs/<n>_<id>/`; scripts that read
  those paths must read `poses/<id>_out.pdbqt` and
  `docking_inputs/<id>.pdbqt`.
- Each kind is its own switch in the YAML (`output.keep_complexes`,
  `keep_raw_docking_output`, `keep_ligand_structures` -- new --, and
  `keep_prepared_inputs`) and on the command line (`--keep-…`, with a new
  `--no-keep-…` that turns off what a `--config` file turned on).
  `keep_ligand_structures` is on by default whenever poses or complexes are
  kept, because a pose cannot be re-analysed without its SDF; turning it off
  logs a warning. `interactions -d poses/`, `screen`, `batch` and `build` find
  the SDF in the `ligands/` folder next to `poses/`. `dock -o DIR` now writes
  `DIR/poses/`, `DIR/ligands/` and `DIR/docking_summary.csv`.
- Per-ligand and receptor working directories are always deleted when a run
  finishes; previously any `--keep-*` flag left them in the temp directory.
  `*_reference.sdf` is no longer written to a retention folder.
- `--overwrite` owns files by name: it removes files named the way Dock2MD
  names them and refuses, deleting nothing, if a kind folder holds anything
  else, including a per-compound folder from an older version.
- Interaction analysis outside MD (`interactions`, `run`, and the ranking
  reference) now scores only the ligand's own PLIP site. Previously a metal
  ion's, cofactor's or co-crystal ligand's own contacts were recorded as the
  compound's. `interactions --complex-dir` refuses a file whose ligand cannot
  be identified, and the new `--ligand-resname` (YAML:
  `complexes.ligand_resname`) names it (DD-276).

- `protein_atom_ids` / `ligand_atom_ids` in `interactions.csv` are now
  always serials of the file PLIP was given. The ligand-side ids from
  reconstructed complexes were one too high, and `--complex-dir` ids could
  drift after a serial gap. `--complex-dir` refuses a file whose atom ids
  cannot be mapped unambiguously, for example because of duplicate
  coordinates (DD-274).

- A metal that PLIP reports coordinated by its own ligand (e.g. heme Fe to
  its pyrrole nitrogens) is no longer recorded as a `metal_complex`
  interaction naming the ligand as a protein residue. The same metal's
  contacts with the protein are kept (DD-275).

- Retained output (`dock -o`, `--keep-*`) is flat by default:
  `<dir>/<index>_<id>/`. `output.retention_layout: sharded` keeps the old
  `<dir>/<NNNN>/<index>_<id>/` layout; resumes continue in the layout on disk
  (DD-270).

- Added actionable installation hints for missing RDKit, MDAnalysis,
  Meeko, and OpenPyXL dependencies.
- Corrected the documented `md init --template standard` and `--execution`
  command forms.
- Reconciled stale implementation and dependency documentation with the
  shipped chemistry, OpenMM, and symmetry-RMSD paths.

### Fixed

- `md_apo.yaml` with `force_field.charmm36` now loads on GROMACS; CHARMM36 apo on
  OpenMM is refused, because it built an amber14 receptor labelled CHARMM36
  (DD-250).
- `force_field.charmm36.cgenff_charmm2gmx_script` now reaches the converter on
  the CHARMM-GUI routes on GROMACS, and `ligand_name: null` no longer blocks
  switching `md_charmm.yaml` to them (DD-251).
- `md run` with `engine: gromacs` no longer requires OpenMM/openmmforcefields
  to be installed (DD-266).
- `final_ranking.csv` no longer contains two `docking_score` columns (DD-253).
- The shipped `examples/protein-ligand-basic` receptor gains its C-terminal `OXT`,
  so the OpenMM engine can prepare it; the example was repaired, not the package
  (DD-283).

- Dock2MD's own element-only PDBQT atom names no longer log three atom-mapping
  WARNINGs per ligand; real names that fail to match still warn (DD-262).

- `dock --overwrite` / `run --overwrite` no longer leave a previous run's
  `NNNN/<index>_<id>/` pose directories beside the new run's in a
  retained-output folder; a folder holding unrecognised entries inside that
  layout is refused instead (Colab F-10, DD-255).
- `dock` and `validate-docking` refuse a docking box that encloses fewer than
  5 receptor heavy atoms, instead of docking into empty space (Colab F-20,
  DD-256).

- Resuming an interrupted `dock` run no longer re-docks compounds that
  already docked (DD-269).
- rDock now strips isotopically labelled hydrogens before writing the
  docking SD input and reports the conversion.
- Restoration now copies heavy-atom metadata from the same hydrogen-stripped
  molecule that supplies the coordinates.
- S7 atom-mapping ambiguity provenance is preserved on partial mappings.
- Chemistry references whose charge contradicts their hydrogen count (e.g. a
  mol2 `N.4` on a neutral amine, or any radical) are now refused with the atom
  named, instead of failing as "no topological isomorphism"; isotope-labelled
  references now match (DD-257).

- `md run --device` now selects the OpenMM platform (previously ignored; OpenMM always ran on CPU). The platform used is printed and recorded in `run_manifest.json` (F-17, DD-261).

- `engine: openmm` now honours `solvation.box.type` and `solvation.ions.*`
  (it previously always used 0.15 M NaCl in a cube). Its padding now matches
  `editconf -d` (2 × `distance_nm`). Triclinic boxes and unmapped ions are
  refused (DD-267).

- `chembl retrieve` retries dropped connections (disconnect, reset, timeout,
  truncated body) with the same backoff as HTTP 5xx, reports a final network
  failure as a `ChemblError` instead of a traceback, and logs progress per page
  (DD-259).
- `chembl.yaml` accepts `structure.allow_salts` (DD-045 largest-fragment
  policy, recorded in provenance), and the salt rejection names the option the
  current command accepts (DD-260).
- An installed admet-ai that fails to import (e.g. chemprop 2.3 with a
  conda-forge rdkit) is reported with its real failing import instead of
  "pip install dock2md[admet]" (DD-258).

- `md run --device gpu` (GROMACS) no longer stops at energy minimisation: EM gets
  only `-nb gpu`, dynamics stages keep the full GPU flag set (DD-268).

- `batch`/`build --mode md` use the `<ID>.sdf` that `dock` writes beside each
  pose when no `-l` is given; `batch` exits non-zero when it builds nothing
  and refuses a file for `--ligand-dir` (DD-263).
- `dock2md rank` fills `gnina_execution_primary_score` in `final_ranking.csv`
  for GNINA datasets (DD-265).
- `final_ranking.csv` and the run manifest record the execution-time score for
  every engine. The column `gnina_execution_primary_score` was blank on every
  row for all engines except GNINA; it is now `execution_primary_score` and
  holds the native score name (`vina_affinity`, `minimizedAffinity`, `CNNscore`,
  ...). Readers of the old column name must switch to the new one (DD-293).

## [0.2.0]

The state at the existing tag. Pre-dates this changelog; see
`docs/DESIGN_DECISIONS.md` and `docs/EVIDENCE_LEDGER.md` for the record of
what landed before it.
