# Pre-specified design: three 5 ns Protocol v1 replicas of four corpus systems

**Status: PRE-SPECIFIED once this design is merged to `main` and before the first 5 ns run starts (DD-442).** The word
is "pre-specified", not "pre-registered": the repository is private and no public pre-data artifact exists. The
design's anchor is the **merge commit of the pull request that adds `validation/replicas_2026_11/`**, which is the
tip of `main` at the time any run may begin, together with GitHub's recorded merge time (commit author dates are set
by the author and are not used as evidence of timing). This pull request was reviewed after its first commit; the
fixes that review required are in later commits of the same pull request, which is why the anchor is the merge and
not the first commit. A file cannot hold its own commit hash, so the anchor SHA is written in DD-442's addendum
before the first run and in the results commit, not here. Every number below either cites a file (`path:line`) or is
marked **PROPOSED** and was then fixed by the owner on 2026-10-28 (section 10). Paths without a root are relative to
the repository; `D:` means `/mnt/d/Research_works/Dock2MD/Claude`. Drafted by an Opus subagent from the tree at
`2310cdd`, reviewed by a second Opus subagent, and built on `origin/main` `767645b`.

## 1. Question, and what each outcome lets the manuscript say

**Question.** Under the frozen Protocol v1, run from the archived inputs on a GPU, does each system's named contact
persist, and does its ligand stay in the pocket, across three independent 5 ns replicas?

The archived evidence for these systems is one 1 ns run each with `gen-seed = -1` (`validation/corpus.yaml:211-212`,
`:270-271`, `:637-638`), and VAL-013 has already shown that one such run can misdescribe a contact (29.7 % in the
archived run against 44.6 / 78.2 / 97.0 % in three replicas, `validation/protocol_v1_archive.yaml:116-118`).

Claims the manuscript may make, by outcome:

- **Held** (section 4): "In k of n independent 5 ns Protocol v1 replicas, <contact> was present in at least 50 % of
  frames and the ligand stayed within 0.40 nm (median heavy-atom RMSD, pocket fit) of its starting pose." k and n are
  always stated.
- **Not held, no large excursion:** "The ligand's heavy-atom RMSD stayed below 1.0 nm throughout in k of n
  replicas, but <contact> fell below 50 % of frames in m of them." The 1 ns statement for that system is then
  qualified in the paper. "Stayed below 1.0 nm" is a statement about a maximum RMSD after a pocket fit, not a proof
  that the ligand never left: a flexible tail or a symmetry-equivalent flip can raise it, and a ligand that leaves and
  returns is not distinguished from one that never left except by the contact occupancy itself.
- **Ligand displaced** (any frame above 2.0 nm, which the comparator reads as a periodic image): counted in the
  denominators as pose not kept and excursion exceeded, flagged, and the trajectory is inspected (DD-443). Reported as
  a result in the same table.
- **Run not counted** (refused, crashed, incomplete, failed the protocol check): reported as such with its status,
  never omitted; the count k of n states how many replicas the denominator holds.

Not claimable under any outcome: any binding free energy or affinity; convergence or equilibrium occupancy (3 x 5 ns
is a stability check); that GPU and CPU runs are equivalent; anything about systems not run, including VAL-005 and
the other corpus members; for VAL-006, which chain's Asp25/Asp29 makes the contact (section 2, DD-440); for VAL-010,
global protein observables (section 2). Every ligand here is simulated in the protonation state its reference SDF
declares (none carries an `M  CHG` line, so imatinib's piperazine, donepezil's piperidine and folate's carboxylates are
all neutral): the results describe that model, not physiological protonation, and say nothing about why a contact that
needs a charge is or is not held. The VAL-003 "literature" contact has no citation in the corpus
(`corpus.yaml:190`), and whether its MD starting pose is the pose whose redocking is recorded at 0.38 A
(`corpus.yaml:194`) was not verified.

## 2. Systems

Atom counts are the second line of each archived `run_output_v1/prep/system_ions.gro` on D:; templates and ligand
charges are from each run's own config and reference SDF (none of the four SDFs has an `M  CHG` line, so all four
ligands are formal charge 0).

| id | PDB | ligand | atoms (archive) | start pose | contact scored | contact source |
|---|---|---|---|---|---|---|
| VAL-003 | 1IEP | STI (imatinib) | 78,294 | Vina-docked pose 1 (not the crystal pose) | MET318 `hydrogen_bond` | literature (`corpus.yaml:191-192`), citation "to be filled" (`:190`) |
| VAL-004 | 1RA2 | FOL (folate) | 38,530 | crystal pose | ASP27 `salt_bridge` | literature (`corpus.yaml:248-249`) |
| VAL-006 | 1HXW | RIT (ritonavir) | 64,217 | crystal pose | ASP25 `hydrogen_bond`; ASP29 `hydrogen_bond` | literature, declared as `A:ASP25`, `A:ASP29` (`corpus.yaml:398-400`) |
| VAL-010 | 4EY7 | E20 (donepezil) | 104,247 (bridged); 104,245 (TER-split, measured 2026-10-28) | crystal pose | PHE295 `hydrogen_bond` (primary); TYR337 `pi_cation` (secondary) | wwPDB/PDBe annotation, not literature (`corpus.yaml:553-573`, `:620-622`) |

**VAL-010's corpus role** is "ligand detection and override, not interaction recovery" (`corpus.yaml:584-588`), and
its contacts are computed annotations, so it is in this study for scale and for the first GROMACS run of a TER-cut
4EY7 receptor, not as a literature test of a contact.

All four archived runs used the pre-rename minimal YAML, GAFF2, 300 K, 1 ns; EV-BENCH-275
(`docs/evidence/EVIDENCE_LEDGER_part4.md`, "md_basic to md_standard") shows the shipped `md_standard.yaml` generates
identical `.mdp` files in all four stages, so `md_standard` is the template for all four. None needs `md_charmm`.
All four archived runs are members of the v1 archive (`validation/protocol_v1_archive.yaml:44-62`, `:127-130`).

**How a contact is defined and scored.** The corpus records a residue and an interaction type only; there is no atom
pair or cutoff in it. The definition is therefore the package's: per-frame PLIP detection on the package's own
trajectory, aggregated by `src/dock2md/interaction_occupancy.py` into `analysis/interaction_occupancy.csv`
(`residue`, `interaction_type`, `occupancy_fraction`; stride 1, 501 frames at the template's 10 ps interval). The
scorer is `validation/dd151_comparator.py` `contact_occupancy`, unchanged: a missing row is 0.0. PLIP's thresholds are
not restated because the package does not set them; each run records the PLIP and Open Babel versions, and Open
Babel's build is known to move occupancies (EV-BENCH-232, up to 0.129 on VAL-005).

**DD-440 applies to every system.** The table keys every residue `X:<RES><num>`. For VAL-003, VAL-004 and VAL-010
(one protein chain each, no insertion codes at the scored residues) residue name and number identify the residue
uniquely. **For VAL-006 they do not**: both chains carry ASP 25 and ASP 29 (`validation/systems/VAL-006_1HXW_RIT/
inputs/complex_generic.pdb`), so `X:ASP25` is the union of Asp25 and Asp25' per frame. The corpus's `A:ASP25` cannot
be scored from the package's output. This design scores "ASP25, either chain" and "ASP29, either chain" and says so;
it adds no chain-resolving script, which would be a local workaround for DD-440. The trajectories are kept, so the
analysis can be re-run once DD-440 is fixed.

**VAL-004 caveat.** The reference SDF is the neutral CCD tautomer; `salt_bridge` is PLIP's group-based perception, not
a statement about charge state.

**VAL-010.** The archived input cannot be run: its receptor has two `REMARK 465` gaps (PRO 258 to ASN 265, 7.11 A;
ASP 494 to PRO 498, 4.05 A) that `pdb2gmx` bridged in every archived run (`corpus.yaml:601-619`), and since DD-311
GROMACS refuses it (`src/dock2md/preparation_engine.py:577-581`; the refusal was measured in `D:/experiments/
VAL-010_4EY7/gap_route_check_2026-10-03/README.md`). The study therefore runs `complex_ter_split.pdb`, the input plus
two `TER` records, registered in `validation/systems/VAL-010_4EY7_E20/assets.yaml` with a committed derivation
script. It is byte-identical to the route check's variant A. Before this commit, `dock2md md prepare` on the
generated VAL-010 config was run on this tree and gave 104,245 atoms, three protein fragments, 32,008 waters and 9
Na+ (the route check's figures), so the input is known to prepare. The archived 1 ns run (bridged) and these runs
(cut) differ in input; the comparison table says so. TYR337 never appears as `pi_cation` in the archived run or in
the four DD-151 v1 replicas; it appears as `hydrogen_bond` (1.00, 1.00, 0.88, 1.00, 0.35; EV-BENCH-247), the type
PDBe says it is not (`corpus.yaml:565-573`). The expected value for TYR337 `pi_cation` from existing data is 0.0. It
is reported as secondary; PHE295 `hydrogen_bond` is VAL-010's primary contact; the TYR337 `hydrogen_bond` row is
reported but never cited as a contact. Global observables (RMSD, RMSF, radius of gyration) of either input are not
to be cited (`corpus.yaml:609-612`).

**VAL-003.** The archived input is a Vina-docked pose rebuilt by `dock2md build`
(`experiments/VAL-003_1IEP/reconstructed_complex.pdb/docked_sti_pose1_complex.pdb`), not the crystal pose, and the
system has no DD-145 asset manifest. Its RMSD reference is therefore the docked start pose. The docked pose's RMSD to
the crystal STI is measured in the preflight (section 7) and reported beside the VAL-003 row.

**VAL-004, VAL-006.** Usable as archived; both start from the crystal pose, and both have historical docking FAILs
(`corpus.yaml:251`, `:402`), so their MD says nothing about docked poses.

## 3. Protocol

Each run's config is the shipped `src/dock2md/templates/md_standard.yaml` with only the keys in
`manifest.yaml: config_keys_set_per_run` changed, written by `make_configs.py`: the system's complex file, ligand
reference, resname and identifier; `protocol.production_length_ns: 5.0`; `protocol.seed`; `execution.resume: true`;
`output.workspace`. `protocol.version` stays `v1`, `execution.replicas` stays 1, and the full default
`analysis.capabilities` list stays. `make_configs.py` and its unit test assert that nothing else differs.

**Replicas are separate workspaces with distinct seeds**, the DD-151 mechanism (`experiments/
dd151_v1_v2_experiment_manifest.yaml:76-79`) and DD-406's (one `md run` per replica, own seed;
`docs/decisions/DESIGN_DECISIONS_part8.md`, DD-406). `execution.replicas > 1` is not used: it puts all replicas under
one workspace with one preparation and is outside what the archive verifies per run
(`protocol_v1_archive.yaml:107-109`). Separate workspaces re-run preparation, so ion placement differs between
replicas (DD-406, measured), in addition to the starting velocities.

**Seeds.** seed = 61000 + 10 x s + r, with s = 1 (VAL-003), 2 (VAL-004), 3 (VAL-006), 4 (VAL-010) and r = 1..3:
61011-61013, 61021-61023, 61031-61033, 61041-61043. None collides with the seeds already used (20260807-20260811 and
50001-50045; a unit test checks). `protocol.seed` sets `gen-seed` for NVT velocities only; `ld-seed` is never written,
so the thermostat and barostat are reseeded every run (`src/dock2md/mdp_generator.py:364-377`, DN-026). The seed
labels a replica; it does not make it reproducible.

**Names.** `<system dir>/rep5ns_v1_replica_0<r>.yaml` writing to `run_output_v1_rep5ns_replica_0<r>`. The archive scan
matches `*/run_output_v1` exactly (`protocol_v1_archive.yaml:265-267`), so these are neither scanned nor members; the
archive is not changed.

**GPU, on the command line only.** `dock2md md run <config> --device gpu --threads <N>` (CLI-only by DD-085). `--device
gpu` makes `md run` refuse loudly on a non-CUDA build and passes `-nb/-pme/-bonded/-update gpu` to dynamics stages
(`src/dock2md/execution_preferences.py:57-72`). No YAML key and no package file carries a device or thread count.
`--threads` is the VM's vCPU count, recorded (8 on the proposed VM). Invocation is the `dock2md` entry point, never
`python -c` (CLAUDE.md section 0.6).

**Expected differences from the CPU archive, recorded and not corrected.** Hardware (workstation CPU against one L4);
GPU kernels and their non-deterministic summation order; the `-update gpu` path; a different Dock2MD commit (the
archive: `db7ed17`, `ab2dc6c`); for VAL-010, a cut receptor; possibly a different Open Babel build. Each run's
`PROVENANCE.md` and `run_manifest.json` record these; `DEVIATIONS.md` lists any they do not.

**Protocol identity, per run.** After each run `run_study.sh` runs `python validation/protocol_identity.py <workspace>`.
`seed` and `production_length_ns` are free keys (`protocol_identity.py:196-204`), so the expected verdict is
`PROTOCOL_V1_VERIFIED`. A run with any other verdict is reported under it, kept, and not scored for the primary
endpoints; it is not re-run to obtain a pass. The verdict certifies the `.mdp` files only, not the hardware path.

## 4. Endpoints and thresholds (fixed before any 5 ns data)

Grounding data, all 1 ns Protocol v1, CPU:

- Contact occupancy, archived run: MET318 hbond 1.0000 (VAL-003); ASP27 salt bridge 1.0000 (VAL-004); ASP25 hbond
  1.0000 and ASP29 hbond 0.8812, chain-merged (VAL-006); PHE295 hbond 1.0000, TYR337 hbond 1.0000, no TYR337
  pi_cation row (VAL-010).
- DD-151 v1 replicas (EV-BENCH-247): ASP27 salt bridge 1.00 in all five; PHE295 1.00, 1.00, 0.99, 1.00, 0.74.
- Ligand heavy-atom RMSD to the start pose, pocket C-alpha fit, per-run medians: VAL-004 0.098, 0.275, 0.356, 0.209,
  0.115 nm; VAL-010 0.206, 0.183, 0.275, 0.248, 0.100 nm (EV-BENCH-247). VAL-003 0.129 (max 0.180) and VAL-006 0.134
  (max 0.242) nm were computed for this design with `dd151_comparator.ligand_rmsd_to_crystal` on the archived runs and
  are in no ledger; the same call reproduced EV-BENCH-247's VAL-004 (0.098) and VAL-010 (0.206) values.

All thresholds are in `manifest.yaml: endpoints` and are the only ones the scorer applies:

- **Contact held** (per replica): occupancy >= **0.50** over all 501 frames. A majority of frames; every scored 1 ns
  value above is >= 0.74, and VAL-013's 0.30 shows sub-majority values occur, so the cut separates "usually present"
  from "intermittent" without being tuned to the archive.
- **Pose kept** (per replica): median ligand heavy-atom RMSD to `prep/system.gro`, pocket C-alpha fit
  (`dd151_comparator.py:160-254`; pocket = residues within 0.8 nm) <= **0.40 nm**. This cut is anchored to the 1 ns
  data (it sits above the largest 1 ns per-run median in these systems, 0.356 nm, so it does not fail runs the archive
  already accepts); it is not an independent standard, and a conventional 0.2 nm (2 A) cut is not applied because the
  comparator exposes only the median, mean, maximum and final value, not the per-frame series. The median and maximum
  are reported per replica so a reader can apply any cut. The package's own `analysis/ligand_rmsd.csv` (backbone fit,
  hydrogens included, reference = first production frame) is reported alongside, not used for the verdict.
- **No large excursion** (per replica): no frame of the run has pocket-fit RMSD above **1.0 nm**. This is the run's
  maximum from the comparator (`max_nm`) used unmodified, so a transient excursion counts against it. It is called an
  excursion check, not "retention", because it cannot tell a ligand that left from a flexible tail, or from a
  symmetry-equivalent atom swap (no symmetry correction is applied); a run that fails it is looked at, not only counted.
- **Ligand displaced** (any frame above 2.0 nm): the comparator refuses to score such a run, reading it as a broken
  periodic image (`dd151_comparator.py:63`, `:249-253`). Over 5 ns it can equally be the ligand leaving (DD-443). The
  scorer therefore counts the replica, with the pose not kept and the excursion check failed, flags it, and the
  trajectory is inspected; the contact occupancy of such a run is still read. A replica that lost its ligand never
  drops out of the denominators, so two replicas that hold a contact beside one that lost the ligand read 2 of 3, not
  2 of 2.
- **Counted replicas.** A replica is counted if it completed (exit 0, the expected 501 frames, an occupancy table) and
  its protocol verdict is `PROTOCOL_V1_VERIFIED`, whether it was scored or displaced; or if it failed for a scientific
  reason (section 5), in which case every endpoint is negative. A replica that is short of frames, without an
  occupancy table, not `PROTOCOL_V1_VERIFIED`, classified as an infrastructure failure with its retry pending, or
  unclassified is listed with its status and is not counted; `n_launched` and the status counts are always reported
  beside k of n, and an unclassified failure makes its system "not assessable".
- **System level**: a system holds a contact if it is held in at least **2** of the counted replicas, always reported
  as k of n; a system with fewer than 2 counted replicas is "not assessable".

**Secondary (descriptive, no verdict).** Backbone RMSD from `analysis/rmsd.csv`; temperature offset and density drift
at the start of production from `analysis/thermodynamics.csv` (`production_start`, as in DD-348 / EV-BENCH-247). For
VAL-010 the backbone RMSD describes the TER-cut structure and is not compared with the archived bridged runs. The
VAL-010 TYR337 `pi_cation` row and the 1 ns-to-5 ns comparison per system are secondary.

## 5. Reporting rules

Every launched run appears in the results table: succeeded, refused (a loud package or GROMACS refusal), or crashed
(anything else), kept separate. There is no futility stop and no stop on a result: only an invalidation (protocol
drift, a defect) stops the study, and then it stops and is reported. Retry policy is DD-151's: one retry, in a new
`_retry1` workspace with the same seed, for an **infrastructure failure**; a second failure stops the study for the
owner (`dd151_v1_v2_experiment_manifest.yaml:136-155`).

What is infrastructure and what is not is decided here, before any run, because GPU runs are not deterministic and a
same-seed retry of an unfavourable trajectory would replace it. **Infrastructure** (retry allowed): the process was
killed or the VM preempted or disconnected and `--resume` cannot continue it; a disk-full, network or OS error; a
failure in `grompp`, ACPYPE or file handling before any dynamics step. **Scientific** (no retry, reported as a
result): any failure that arises from the simulated system itself, namely a LINCS or SETTLE failure, "particles moved
more than the cut-off", a NaN or infinite energy or force, a minimisation that does not converge, a domain-decomposition
or pressure-scaling error from a collapsing box, and any package or GROMACS refusal. When the log does not settle it,
the run is treated as scientific and the owner decides.

`run_study.sh` stops at the first non-zero exit and refuses to run the same config again in place. The owner then
classifies the failure from the log, writes the classification in `DEVIATIONS.md` and in the classification file the
scorer reads (`score_replicas.py --classification`, `{system: {replica: infrastructure|scientific}}`), and acts:
a **pure interruption with an intact checkpoint** (OOM kill, SIGTERM, a dropped connection) is continued in the same
workspace with `run_study.sh --continue`, which is a continuation, not a retry; any **other infrastructure failure**
gets the one retry (`make_configs.py --retry SYSTEM:REPLICA`, then `run_study.sh --retry`), scored in place of the
original, both reported; a **scientific failure** is neither continued nor retried and is **counted with every endpoint
negative** (contact not held, pose not kept, excursion exceeded), so an unstable system lowers k of n instead of
vanishing from it. A refusal is scientific by rule. An unclassified failure is flagged and makes its system "not
assessable" until it is classified. A retry workspace beside an original that completed, was refused, or was classified
scientific is reported and not scored. A run whose dynamics completed but whose analysis step failed (a non-zero exit
with a trajectory on disk) is classified like any failure; its trajectory is kept and may be re-analysed, never
re-simulated, and the re-analysis is recorded as a deviation.
Reserve runs (section 7) serve only that rule, never to add replicas after seeing data. A ligand leaving the pocket is
a result. Any defect found becomes a DD or DN and is reported; it is not worked around in a script.
`validation/replicas_2026_11/DEVIATIONS.md` records every departure from this document with date, reason and effect,
including environment differences the run record does not capture.

## 6. Analysis plan

1. Per run, on completion (done by `run_study.sh`): `protocol_identity.py`, output saved beside the workspace, a
   checksum manifest of the workspace, and a stop if the check does not verify.
2. `score_replicas.py` reads `manifest.yaml`, imports `ligand_rmsd_to_crystal`, `contact_occupancy` and
   `production_start` from `validation/dd151_comparator.py` without modification, and `verify_protocol_identity`, and
   writes `results.json` with every per-run value, status, verdict, seed, path and flag, and the k-of-n summaries. A
   run is "scored" only if its exit marker is not a failure, its trajectory has the expected 501 frames, and its
   occupancy table exists. It runs no simulation and writes no run directory. It is committed in this pull request,
   before any 5 ns run finishes.
3. `dock2md md plot` over each system's three `ligand_rmsd.csv` and `rmsd.csv` for the supplementary figure.
4. Manuscript table: one row per system; contact and source, per-replica occupancy, k of n held, per-replica median
   and maximum ligand RMSD, k of n pose kept, k of n without a large excursion, the number of replicas launched and
   counted, and the archived 1 ns value beside it, labelled "1 ns, CPU, different input" for VAL-010. Figure:
   per-replica ligand RMSD time series, four panels.

Statistics are descriptive: per-replica values, median and range. No hypothesis test is made: with n = 3 replicas per
system the smallest attainable two-sided exact p for any rank test is above 0.05, there is no comparison arm, and the
question is persistence, not a difference. No pooling across systems.

## 7. Resource plan

**Throughput (measured, other systems).** T4: 80.7 ns/day for a 55,010-atom GAFF2 system and 43.2 ns/day for a
104,416-atom CGenFF system, single 0.1 ns runs (`colab/README.md:59`); 52.4-53.5 ns/day for three docked AChE
complexes on the TER-split 4EY7 receptor, GAFF2, `nt` 2 (EV-BENCH-267, `EVIDENCE_LEDGER_part4.md:2199`). L4: about 101
ns/day for the 150,792-atom UOX system (`docs/GCP_VM_DECOMMISSION_AND_REBUILD.md:105-108`). None was measured on
VAL-003, VAL-004 or VAL-006.

**Estimate on a T4 (PROPOSED, scaled by inverse atom count from 80.7 ns/day at 55,010 atoms; VAL-010 capped at the 43
ns/day measured for about 104k atoms):** VAL-004 about 115, VAL-006 about 69, VAL-003 about 57, VAL-010 about 43
ns/day, i.e. 1.0, 1.7, 2.1 and 2.8 h of production per replica; 7.7 h per replica set, 23 h for 60 ns. With
equilibration, preparation and PLIP analysis of 501 frames, about 30 VM hours on a T4 (budget 45). An L4 is expected
to be roughly 2-3 times faster; not measured on these systems. The owner chose an L4.

**Budget.** 60 ns planned; up to 40 ns reserve (eight 5 ns runs) for DD-151-rule retries only; ceiling 100 ns.

**Order.** Replica-major, small to large within a set: r1 of VAL-004, VAL-006, VAL-003, VAL-010; then r2; then r3. A
stopped study leaves balanced sets. One run at a time (`run_study.sh`).

**Preemption and disconnection.** `execution.resume: true` in every config; after an interruption the same command
with `--resume` skips completed stages from the ledger and continues an interrupted stage with `mdrun -cpi`
(`src/dock2md/cli/md.py:203-218`). `run_study.sh` adds `--resume` when the workspace exists. Resume across a GPU run
has not been exercised in the repo's evidence; the preflight tests it. Launch under `tmux` with the per-run `.exit`
marker; never test liveness with `pgrep -f`. A standard (not spot) VM is used.

**Disk (PROPOSED).** Archived 1 ns workspaces are 107-348 MB; VAL-010's `production.xtc` is 38.9 MB per ns. At 5 ns,
at most 1.5 GB per run, 15 GB for twelve, 30 GB with reserve. A 100 GB data disk suffices.

**VM runbook.**
Nothing in this runbook has been run on a VM; the pieces that were recorded elsewhere are cited, the rest is marked
untested. Treat the first VM session as part of the preflight and write what differed in `DEVIATIONS.md`.

1. **VM.** One L4 (g2-standard-8, standard provisioning, Debian 12, a 200 GB data disk, formatted, mounted and put in
   `/etc/fstab`): the recorded `gcloud` command is in `docs/GCP_VM_DECOMMISSION_AND_REBUILD.md:140-152` (marked there as
   not run since the VMs were deleted; L4 capacity in `us-central1-b` was sometimes unavailable).
2. **Driver.** NVIDIA's Debian 12 repository (`cuda-keyring`, then `nvidia-driver`; the doc names `cuda-toolkit-12-6`
   for a system toolkit, which the conda GROMACS build does not need). `nvidia-smi` must list the L4 before going on.
3. **GROMACS and the package, without the private repository's credentials.** From the workstation, at the design's
   merge SHA `<sha>`: `git bundle create dock2md_<sha>.bundle main` (or the merge commit's branch) and copy it with the
   input bundle (step 5). On the VM: `git clone dock2md_<sha>.bundle dock2md && cd dock2md && git checkout <sha>`. A
   bundle keeps `.git`, which a `git archive` tarball would not: without it `run_manifest` cannot record the Dock2MD
   commit of each run (`src/dock2md/run_manifest.py:574-595` returns None) and the study would not record which code it
   ran. `git rev-parse HEAD` must print `<sha>`; if it does not, write that in `DEVIATIONS.md` before any run.
   Then `mamba env create -f colab/environment-colab-full.yml` in the clone. That file adds the
   conda-forge `gromacs 2026.3 nompi_cuda` build (CUDA 12.9 build, runs on a CUDA 13 driver) to the project environment
   and is the route the Colab T4 runs of EV-BENCH-267 used; the base `environment-md-gromacs.yml` has no GROMACS. If the
   solve fails on a CUDA 13 driver, see the `cuda-version` note at `colab/build_notebook.py:288-295`. Then
   `PYTHONNOUSERSITE=1 pip install -e . --no-deps` in the clone. Untested on this VM image. Open Babel's version is
   recorded, not matched to the archive.
4. **Save to `env_record/`:** `gmx --version` (must say `GPU support: CUDA`), `dock2md --version`, `python -c "import
   dock2md; print(dock2md.__file__)"` (must be the clone), `dock2md doctor`, `obabel -V`, `conda list --explicit`,
   `git rev-parse HEAD` and `git status --short` (must be clean).
5. **Inputs.** On the workstation: `stage_inputs.py --experiments-root <repo checkout>/experiments --out <bundle>`
   (writes `SHA256SUMS`), copy the bundle; on the VM `sha256sum -c SHA256SUMS`, then `make_configs.py --inputs-root
   <bundle>`.
6. **Preflight (not counted, recorded in DEVIATIONS.md):** (a) `dock2md md prepare` on all four replica-1 configs;
   (b) one scratch `md_standard` run of 0.01 ns with `--device gpu`, confirming `-update gpu` is accepted with
   c-rescale; (c) SIGTERM that scratch run during production and re-run with `--resume`, confirming it continues from its
   checkpoint, and that `--resume` on a completed workspace does not redo or break the analysis; (d) done on the
   workstation before the pull request: VAL-003's docked starting ligand is **0.767 A** from the crystal imatinib (RDKit
   graph-matched, symmetry-aware heavy-atom RMSD, no alignment; `start_pose_rmsd_val003.py`), so the "docked pose" start
   is close to the crystal pose. RDKit printed "more than one matching pattern", the expected message for a symmetric
   ligand. That figure is not the redocking RMSD recorded in the corpus (0.38 A, `corpus.yaml:194`); whether the two
   describe the same pose is unverified.
7. **Run.** `run_study.sh <bundle> 8` in `tmux`; per run it appends to the log and exit marker, checks protocol
   identity (recording the exit code in `<config>.identity`), writes a checksum manifest, and stops on any failure
   (section 5). Use `--only DIR REP` for one run, `--continue DIR REP` to resume the same workspace after a pure
   interruption, and `--retry DIR REP` (after `make_configs.py --retry`) for the one allowed retry.
8. **Copy back** to `D:/experiments/<dir>/` with `rclone` or `gsutil` plus `sha256sum -c`; stop the VM after each phase,
   delete it when the copy is verified.

## 8. Preconditions and risks

Before the first run: this design merged to `main` and its merge SHA written in DD-442's addendum; DD-442 and DD-443
claimed and committed; `complex_ter_split.pdb` committed with its derivation script (done); `manifest.yaml` with full
SHA-256 of every input (done, checked by `make_configs.py` and `stage_inputs.py`); the scorer committed and tested
(done); the VM's GPU build verified (runbook step 4) and the preflight (a) to (c) passed.

Risks: GPU against CPU divergence (recorded, not corrected; no equivalence claim); VAL-004 and VAL-006 start from
crystal poses and say nothing about docked poses, whereas VAL-003 starts from a docked pose; VAL-010 runs on a
different input from its archive; VAL-006's chain-merged labels (DD-440); Open Babel build sensitivity of PLIP
occupancies (EV-BENCH-232); the comparator's 2.0 nm refusal on a real exit (DD-443, handled in the scorer by counting
the replica as displaced, not by changing the comparator); untested GPU resume (preflight); an untested VM image
and CUDA-conda route (runbook step 3).

**Conflict with a recorded decision.** DD-441 item 6 (2026-10-28) decided "Longer corpus replicas: not run". This
study reverses that item at the owner's request on the same day, now that a GPU is available. DD-442 says so. The
manuscript's scope sentence changes only if the results are cited.

## 9. Commit plan

Lane 3 throughout (`docs/AI_GIT_POLICY.md`): `validation/`, a DD, an evidence entry and a scientific claim.

1. **Design pull request (before data):** `validation/replicas_2026_11/` (`DESIGN.md`, `manifest.yaml`,
   `make_configs.py`, `stage_inputs.py`, `score_replicas.py`, `run_study.sh`, `start_pose_rmsd_val003.py`),
   `validation/systems/VAL-010_4EY7_E20/` (derivation script, `inputs/complex_ter_split.pdb`, `assets.yaml` entry), a
   unit test, DD-442, DD-443 and their index rows. Its merge commit is the anchor (see the header); its SHA is written
   in DD-442's addendum before the first run.
2. **Results commit (after data):** `results.json`, `DEVIATIONS.md`, an `EV-BENCH-<n>` entry and `corpus.yaml` evidence
   blocks (`md_replicas_5ns_v1`, modelled on `corpus.yaml:146-163`) by path-scoped partial stage. No archived run, no
   frozen file and no existing evidence entry is edited.

## 10. Decisions fixed by the owner (2026-10-28)

1. **VAL-010 is run** from the TER-split input as a labelled corpus input; if the owner later rejects the route it
   is dropped and the study is 3 x 3, not substituted.
2. **VAL-003 keeps the archived docked pose** (comparable to the archive); the docked pose's RMSD to the crystal is
   measured in the preflight.
3. **VAL-006 is scored "either chain"**; DD-440 is fixed separately and the trajectories are re-analysed later.
4. **VAL-010 contacts:** PHE295 `hydrogen_bond` primary, TYR337 `pi_cation` secondary with expectation 0.0.
5. **Thresholds:** 0.50 occupancy, 0.40 nm pose RMSD, 1.0 nm excursion limit (maximum over the run), at least 2 of the
   counted replicas. (The excursion check uses the maximum over the run instead of the first draft's last nanosecond,
   so the comparator's functions are used unmodified; after review it is named an excursion check, not "retention".)
6. **Hardware:** an L4 on a standard VM, `--threads 8`, analysis on the VM.
7. **Environment:** a fresh conda-forge CUDA build; the Open Babel version is recorded, not matched.
8. **Seeds and names:** as in section 3.
9. **DD-441 item 6 is reversed**; the manuscript scope sentence changes only if the results are cited.
