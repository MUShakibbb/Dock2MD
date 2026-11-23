# Docking input support

Per-engine details of how Dock2MD reads pre-existing docking output. This text was moved here unchanged from the former README section "Current docking input support"; the summary table of engines and their maturity is in [FEATURES.md](FEATURES.md).

This section covers reading *pre-existing* docking output. Seven
docking-output formats are currently supported, selected via `--engine`
(`build`/`batch`/`interactions`/`screen`/`rank`; defaults to `vina`;
never auto-detected); `build` and `batch` also accept `generic` for a
pose with no docking-engine provenance. Separately, `dock2md run` and
`dock2md dock` can *execute* a real docking binary themselves for five
engines (Vina, Smina, GNINA, AutoDock4, rDock -- not Glide/GOLD); on
those two commands `--engine` names the engine to execute, not a format
to read -- see
[docs/USAGE.md](USAGE.md) §8a.

- **`vina`** (default): AutoDock Vina-style / Vina-compatible PDBQT
  output.
- **`rdock`**: rDock/rxDock multi-record SD/SDF docking output.
  Detects which of the two empirically observed score-tag families a
  file uses (classic rDock's `SCORE`, or the actively-maintained
  rxDock fork's namespaced `rxdock.score`) rather than assuming one.
  Pose rank is always derived by sorting on that score -- raw SD
  record order is confirmed (on a real docking run) not to be rank
  order.
- **`smina`**: Smina PDBQT output -- confirmed empirically to share
  Vina's exact atom-record grammar (Dock2MD's existing PDBQT pose
  parser reads it unmodified); only the score line differs
  (`REMARK minimizedAffinity`, not Vina's `REMARK VINA RESULT:`). Raw
  `MODEL` order is confirmed to already be rank order, same as Vina.
- **`gnina`**: GNINA PDBQT output -- same atom-record grammar as
  Vina/Smina, but exposes three real score terms per pose
  (`minimizedAffinity`, `CNNscore`, `CNNaffinity`), selectable via
  `--gnina-score` (default `cnnscore`, matching GNINA's own default
  pose ordering). Confirmed empirically that raw `MODEL` order matches
  `CNNscore` rank but **not** `minimizedAffinity` rank -- pose rank is
  therefore always computed explicitly, never trusted from file order.
  All three score terms are preserved per-candidate in
  `--scores-output`'s `raw_scores` column regardless of which is
  selected as primary.
- **`glide`**: Schrodinger Glide `_pv.maegz` (Maestro pose-viewer)
  output -- confirmed on a real, authentic ~490,000-entry production
  file to be a genuine MULTI-COMPOUND CONTAINER (one physical file
  holds one receptor block plus many thousands of ligand-pose blocks),
  unlike every other supported engine. `-d`/`--docking` may be a
  single container file (the common real case) or a directory of them
  -- every compound inside is discovered automatically, never a
  pre-split-to-many-files workaround. Compound identity is the file's
  own `s_m_title`, verbatim; a real, confirmed case showed the same
  title can legitimately cover chemically distinct structures of the
  SAME atom count, so identity is grouped by `(title, atom_count,
  chemistry_signature)` -- a deterministic RDKit-derived signature
  (3D-conformer-perceived stereochemistry + canonical isomeric SMILES),
  computed only when a (title, atom_count) pair actually has 2+ real
  entries. A dedicated full-file audit found this real (38% of 33,839
  such groups are chemically heterogeneous, always exactly 2 distinct
  structures) -- not a hypothetical precaution.
  `i_i_glide_posenum`/`confnum`/`lignum` are confirmed empirically NOT
  usable as pose-rank fields -- "pose N" instead means the Nth
  occurrence of one resolved identity in file order. Real Maestro
  chemistry (bond order, formal charge, complete explicit hydrogens)
  is trusted directly for reconstruction, same tier as rDock/rxDock's
  native chemistry. `build` is not supported for Glide (its output is
  never one named compound); use `interactions`/`screen`.
- **`autodock4`**: AutoDock4 `.dlg` output -- one file per compound,
  confirmed on a real, self-generated (AutoDock4 4.2.6 + AutoGrid4
  4.2.6, 20 independent GA runs) fixture. Every real docked-pose block
  is prefixed with the literal string `"DOCKED: "`; stripping it
  yields byte-identical Vina-style PDBQT, so the existing PDBQT pose
  parser is reused unmodified. Confirmed empirically that raw run
  order is **not** rank order -- pose rank is always computed
  explicitly from the real "Estimated Free Energy of Binding" score
  (`lower_is_better`, `kcal/mol` -- printed literally in the real
  output). AutoDock4 genuinely distinguishes independent GA runs from
  clustered representative poses; Dock2MD addresses **every run** as a
  pose (never collapsed to only the fewer cluster representatives,
  since that direction is lossy), preserving real cluster rank/sub-
  rank/size/RMSD and secondary energy/Ki terms as auxiliary
  `raw_scores` provenance, mirroring GNINA's pattern. A separate,
  later "lowest energy per cluster" section in real `.dlg` output is
  confirmed to overwrite its atom-type column with an RMSD value and
  is never parsed for atoms.
- **`gold`**: CCDC GOLD `gold_soln_*.sdf` output -- confirmed on a
  real GOLD 5.3.0 self-run (`gold_fitfunc_path = plp`/ChemPLP) to
  write ONE POSE PER PHYSICAL FILE (`gold_soln_<ligand>_m<N>_
  <solution>.sdf`), the mirror image of every other file-backed
  engine. The scoring function actually used is never hardcoded --
  every pose SDF carries a self-describing `Gold.<X>.Fitness` SD tag
  (confirmed real: `Gold.PLP.Fitness`), discovered by regex, so
  GoldScore/ChemScore/ASP output is expected to work with zero code
  changes (inferred from CCDC's consistent tag convention, not yet
  independently verified against a real non-PLP sample). Confirmed
  empirically that raw filename/solution order is **not** rank order
  (a real solution's own trailing index is its original GA-run number,
  not its final rank) -- rank is always computed by sorting each
  compound's sibling files on their own `Gold.<X>.Fitness` score
  (`higher_is_better`, GOLD's fitness functions are GA-maximized by
  construction). GOLD's own real SDF pose output carries complete,
  all-hydrogen chemistry (bond order/formal charge), trusted directly
  for reconstruction like rDock/Glide. Decomposition sub-terms of the
  primary score (e.g. `Gold.PLP.part.hbond`) are preserved in
  `raw_scores`; a genuinely different scoring function reported
  alongside the primary (GOLD's separate rescoring feature) would be
  too, distinguished by an `alt_score:` key prefix -- real if GOLD
  ever writes it, untested since no real multi-function sample exists
  yet. Like Glide, GOLD is licensed CCDC software Dock2MD cannot
  execute itself -- read-only-output support only (`interactions`/
  `screen`/`rank`), never `dock`/`run`. See docs/DESIGN_DECISIONS.md
  DD-096.

The internal architecture (a small `DockingEngineAdapter` protocol
behind `discover`/`identify`/`scan_scores`/`parse_pose`) operates on a
`DockingUnit` (a file path plus an optional, adapter-defined entry
index) rather than a bare file path, so Glide's real, confirmed
multi-compound-container output did not require forcing a pre-split-
to-many-files workaround; every file-backed engine is unaffected
(`entry_index` is always `None` for Vina/rDock/Smina/GNINA/AutoDock4).
See docs/DESIGN_DECISIONS.md (DD-036–DD-038) and
docs/EVIDENCE_LEDGER.md (EV-ADAPT-016–021) for the real-fixture
findings and design rationale.
