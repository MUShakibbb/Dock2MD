# Dock2MD Design Decisions — part 3 of 8

Contains **52 entries**, `DD-091` through `DD-138` in ledger order.

Part numbering is **sequential, not numeric**. The ledger is not in
DD-number order — it has 13 inversions (DD-069 sits after DD-158,
DD-241 before DD-226, and so on) — so a filename asserting a numeric
range such as `_139-177` would be a lie: part 4 contains DD-069. Each
part therefore states its real first and last entry here and in the index.

Index and reading instructions: [`docs/DESIGN_DECISIONS.md`](../DESIGN_DECISIONS.md).

```bash
grep -n '^## DD-<n>' docs/decisions/*.md   # locate one entry
```

---

## DD-091 — [IMPLEMENTED] A directory of per-molecule files is a valid `--ligands` library

**Status: IMPLEMENTED (2026-07-22).** Surfaced from real Colab use: a
user dropped a folder of individual ligand files into `project/ligands/`
and pointed the "Ligand library" box at that folder. Docking failed —
`--ligands` only ever accepted a *single* file, and a directory was
explicitly rejected ("Point --ligands at a ligand library FILE, not a
directory", DD-060B).

**The problem.** "One molecule per file, many files in a folder" is a
completely ordinary batch-docking layout — it is what conformer
generators, `obabel -m` splits, and per-CID download scripts all emit.
Yet the ligand-library input demanded the whole library pre-collected
into one file (a multi-record SDF, or a table). Meanwhile the CLI
*already* accepted directories elsewhere — `--ligand-dir` on
`batch`/`interactions`/`build` reads a folder of reference ligands
(matched by identifier), and pose discovery walks a directory tree
(`discover_pdbqt_files`, `rglob`). So a folder-of-ligands input was the
inconsistent gap, not a new concept for the package.

**Decision.** When `--ligands` (equivalently the `ligands:` config value)
resolves to a **directory**, load it as one combined library:
`discover_ligand_candidates` gains a `path.is_dir()` branch that
delegates to a new `load_ligand_directory`, which reads every supported
per-molecule file in filename-sorted order through the *same* single-file
loaders and concatenates the results. There is no new format parsing —
only orchestration — so each format keeps exactly one code path (the
single-source-of-truth discipline DD-089 established for ranking, applied
again here).

Scope of what a directory collects (`LIGAND_DIRECTORY_EXTENSIONS`):
`.sdf`, `.sd`, `.mol2`, `.smi`, `.smiles` — genuine single/multi-molecule
library files. Deliberately **excluded**: tables (`.csv`/`.xlsx` — a
folder of spreadsheets is not a library) and `.pdbqt` (a docking format,
easily confused with docking *output*). Non-ligand files (a `README`, a
`.png`, a stray log) are ignored; an empty or ligand-free directory is a
hard, actionable error, never a silent empty library.

**Identity is filename-aware**, because a folder of individual files
carries its identity at the file level, not inside each record:

- A file yielding a single record with no embedded name adopts the
  file's stem as its identifier (`id_source="filename_stem"`, a new
  provenance value) — so `100003687_uff.sdf` docks as `100003687_uff`,
  the name the user gave it, not an anonymous `row_1`.
- A file yielding several synthetic-id records gets each id prefixed with
  the stem (`<stem>_row_<n>`), keeping identifiers unique across the
  whole directory.
- A record carrying its own name (SDF `_Name`, a `.smi` name column)
  keeps it unchanged — the record's declared identity always wins.

**Consequences.**
- Strictly additive. A single-file `--ligands` value takes precisely the
  same path it always did; only a directory value, previously a hard
  error, now succeeds. `run` and `dock` both inherit this for free — they
  share the one `discover_ligand_candidates` call site (`run_engine.py`),
  so neither command needed its own change.
- DD-060B's guarantee (a directory never reaches a raw loader's `open()`)
  still holds; a directory is now handled *before* the file checks rather
  than rejected by them. Its test was updated to assert the new
  clean-error-on-empty-directory contract.
- The Colab "Ligand library" caption now advertises a folder as a valid
  input; the user's original folder-of-files workflow just works.
- Tests: `tests/unit/test_ligand_directory_input.py` (RDKit-free `.smi`
  fixtures) covers dispatch, sorted order, filename-stem adoption,
  embedded-name precedence, cross-file identifier uniqueness, non-ligand
  filtering, and the empty/ligand-free hard errors.
- Not changed: `--ligand-reference` (DD-043's single companion-chemistry
  file for one unannotated PDBQT) stays a single file — it pairs with one
  PDBQT, so a directory has nothing to mean there. Reference-ligand
  *directories* remain the province of `--ligand-dir` on
  `batch`/`interactions`/`build`, which already existed.


## DD-092 — [IMPLEMENTED] A docking-ready ligand PDBQT is docked as-is by the docking capability

**Status: IMPLEMENTED (2026-07-22).** Surfaced from real use: a user
pointed `--ligands` at a PyRx-prepared ligand PDBQT and Dock2MD rejected
it — "carries no usable embedded chemistry annotation (no REMARK
SMILES) … a bare ligand PDBQT is rejected as a preparation source"
(DD-043).

**The problem.** DD-043 rejects a bare (unannotated, unpaired) ligand
PDBQT because *reconstruction* — the interaction/PLIP path — needs real
bond orders/aromaticity/stereochemistry that a PDBQT does not reliably
carry. That reasoning is sound for reconstruction and stays. But it was
applied to *all* PDBQT input, including plain docking, where it is
simply wrong: a PDBQT already **is** an engine-native, minimized,
docking-ready ligand — it is exactly what AutoDock Vina/Smina/GNINA/qvina
consume. Every standard docking tool accepts it; only our logic did not.
A user with a folder of PyRx/AutoDock PDBQTs had no way to dock them.

**Decision.** For the docking-only capability (`dock`, and any
`RunConfig.dock_only` execution), dock a bare PDBQT **exactly as given**
— no Meeko round-trip, no RDKit re-embedding, no force-field
re-optimization ("already minimized, don't re-process it"). Mechanism:

- `LigandCandidate` gains a third, mutually-exclusive chemistry source,
  `docking_ready_pdbqt` (alongside `smiles`/`sdf_block`), and the
  `original_format` value `"pdbqt_docking_ready"`.
- `discover_ligand_candidates(..., allow_bare_pdbqt_passthrough=…)`
  threads a flag that `RunEngine` sets to `self.config.dock_only`. When
  set, `load_pdbqt_ligand_source` returns a passthrough candidate for a
  bare PDBQT instead of raising, and `load_ligand_directory` also
  collects `.pdbqt` files (a folder of PDBQTs is a common docking input;
  DD-091 otherwise excludes them).
- The per-candidate pipeline (`_execute_candidate_pipeline`) detects a
  `docking_ready_pdbqt` candidate and skips both `LigandPreparer.prepare`
  and `runner.prepare_ligand`, staging the PDBQT into the compound
  workspace unchanged (`_stage_docking_ready_pdbqt`, a copy so the user's
  file is untouched) and handing it straight to the engine's `execute`.
  Scoring, the absolute score gate (DD-024), and pose retention are
  unchanged.

**Consequences.**
- Strictly scoped. The full pipeline (`run`) still sets
  `allow_bare_pdbqt_passthrough=False`, so DD-043's rejection is intact
  wherever reconstruction actually happens — the doctrine is refined at
  its real boundary (docking vs. reconstruction), not abandoned. A
  companion chemistry file (`--ligand-reference`) still takes precedence
  when supplied, since that is an explicit request for reconstruction.
- `LigandPreparer.prepare` raises a clear error if ever handed a
  passthrough candidate (it has no chemistry to prepare) — reconstruction
  of such a candidate is a caller error, not a silent crash.
- Verified end-to-end against a real PyRx PDBQT: the ligand is now
  discovered and reaches docking execution (previously a hard rejection).
- Tests: `tests/unit/test_pdbqt_docking_passthrough.py` covers candidate
  exclusivity, the passthrough loader, the discovery/threading flag, the
  folder-collects-PDBQT-only-in-passthrough rule, and the prepare()
  guard; `test_pdbqt_companion_chemistry.py` (unchanged) confirms the
  no-passthrough default still rejects.


## DD-093 — [IMPLEMENTED] Receptor PDB element columns are normalized before Meeko preparation

**Status: IMPLEMENTED (2026-07-22).** Surfaced from real use: docking any
ligand against a GROMACS-minimized receptor (`Minimized_4ey7.pdb`)
crashed in Meeko receptor preparation with `RuntimeError: Post-condition
Violation / Element '' not found`, regardless of the ligand — a valid
SDF failed identically to a PDBQT.

**The problem.** Meeko's `mk_prepare_receptor` (via RDKit) requires an
element symbol in columns 77-78 of every ATOM/HETATM record. Many real
receptor PDBs — anything written by GROMACS, and some minimizers — omit
the element column entirely (the line is truncated at ~67 characters).
Standard docking front-ends tolerate this by inferring the element from
the atom name; Meeko does not, and the failure is an opaque
`Element '' not found` deep in an RDKit stack trace with no hint that the
receptor is at fault. Because the crash is in *receptor* prep, it blocks
every docking run against such a receptor no matter what the ligand is.

**Decision.** Normalize the receptor `.pdb` immediately before handing it
to Meeko (both the rigid `_meeko_prepare_receptor_pdbqt` and flexible
`_meeko_prepare_flexible_receptor_pdbqt` paths call the same
`_ensure_pdb_has_elements`). If every coordinate record already has an
element, the original path is returned **unchanged** (zero-cost, no
rewrite). Only when at least one is blank is a normalized copy written
into the receptor workspace — columns 1-76 preserved verbatim, the
inferred element written right-justified in 77-78, everything else
(including non-coordinate records) passed through untouched.

Element inference (`_infer_pdb_element`) is deterministic and
context-aware, never a guess:

- A **monatomic ion** — residue name is itself an element symbol and the
  atom name starts with it (residue `ZN`, atom `ZN`; residue `CA`, atom
  `CA`) — resolves to that full two-letter element. This is the only case
  that yields two letters, which is exactly what disambiguates a calcium
  ion from a protein C-alpha.
- **Every other atom** (i.e. inside a polymer residue) takes its element
  from the first alphabetic character of the atom name. For all standard
  amino-acid/nucleic atoms this is exact (`CA`/`CB`/`CG1`→C, `ND1`→N,
  `OD1`→O, `SG`→S, `HA`/`1HB`→H), and a protein `CA` (residue `GLU`, not
  an ion) correctly stays carbon.

**Consequences.**
- Automatic and invisible for a well-formed receptor (returned
  unchanged); transparent and logged when a fix is applied ("had missing
  PDB element columns — wrote element-normalized copy"). No new flag, no
  user action.
- Applies to the cleaned receptor too: the autobox-from-receptor path
  writes `receptor_autobox_cleaned.pdb` from the (element-less) input, so
  normalization sits correctly at the Meeko boundary, after cleaning.
- Verified end-to-end: with the fix, the previously-crashing receptor
  reaches "Receptor prepared and validated for 'vina'" and docking
  proceeds.
- Tests: `tests/unit/test_receptor_element_normalization.py` covers the
  inference rule (protein atoms, monatomic ions, the C-alpha/calcium
  disambiguation, no-alpha), the write-a-copy vs. return-unchanged
  branches, and non-coordinate pass-through.
- Not changed: element inference is intentionally minimal (fill the
  column from the name); it does not attempt to repair genuinely
  malformed coordinates or add missing atoms — those remain the user's
  responsibility and Meeko's own diagnostics.


## DD-094 — [IMPLEMENTED] A small-molecule PDB is a valid ligand input (bond orders perceived from geometry)

**Status: IMPLEMENTED (2026-07-22).** Requested directly: "PDB also needs
to be supported as a ligand, PyRx also supports PDB as a ligand." A user
pointed `--ligands` at a co-crystal ligand exported to `.pdb`
(teriflunomide, 19 heavy atoms, CONECT bonds, no protein) and got
"Unsupported ligand-library input format '.pdb'".

**The problem.** A `.pdb` carries 3D coordinates and (optionally) CONECT
connectivity, but **no bond orders**. RDKit's PDB reader therefore
flattens aromatic/double/triple bonds to singles -- confirmed on the real
file: RDKit produced `…C1CCC(C(F)(F)F)CC1` (a *saturated* ring, no
nitrile, no carbonyl) instead of teriflunomide. So a naive "read the PDB"
would silently dock the wrong molecule -- exactly the corruption DD-043
guards against. Yet the whole docking ecosystem (PyRx, AutoDockTools)
*does* accept PDB ligands: they perceive bond orders from the real
geometry.

**Decision.** Accept `.pdb` as a ligand-library format via geometry-based
perception, done the ecosystem's way: `load_pdb_ligand_source` shells out
to Open Babel (`obabel <in>.pdb -O <tmp>.sdf -h`), which perceives bond
orders/aromaticity from the coordinates and adds explicit hydrogens, then
reads the result through the SAME `load_sdf_ligand_library` every other
3D source uses -- one downstream code path, no bespoke chemistry here.
Confirmed on the real file: obabel recovers
`c1cc(ccc1NC(=O)/C(=C(\O)/C)/C#N)C(F)(F)F` -- correct teriflunomide.

- `.pdb` is dispatched in `discover_ligand_candidates` and added to
  `LIGAND_DIRECTORY_EXTENSIONS`, so a single `.pdb` ligand OR a folder of
  them both work.
- Identity is the **filename** (obabel titles a PDB-derived molecule with
  the input path, never a real compound name); a multi-molecule PDB keeps
  unique `<stem>_row_<n>` ids.
- `-h` is essential: a crystal PDB is heavy-atom only, and Meeko ligand
  prep rejects an implicit-H SDF ("Need explicit Hs"); obabel places the
  hydrogens by geometry alongside the perception.

**Consequences.**
- Works for both `dock` and `run`: unlike a bare PDBQT (DD-092, docked
  as-is because it is engine-native), a `.pdb` is not docking-ready, so
  it is genuinely prepared into real chemistry -- which is why it is
  usable by the reconstruction path too, not only docking.
- Honesty about the tradeoff: perception is only as good as the input
  geometry. A real crystal/docked pose reconstructs correctly; a poor or
  UFF-distorted geometry may not. The docs say so and recommend SDF/MOL2/
  SMILES when the chemistry must be guaranteed -- this is a documented,
  opt-in perception (the user explicitly supplied a `.pdb`), never a
  silent fallback on some other input type, so DD-043's "never silently
  invent chemistry" principle holds.
- Requires Open Babel (already a Dock2MD tool dependency, used the same
  way as the multi-record MOL2 splitter); a clear error names it if
  absent.
- Scope: a `.pdb` ligand is expected to contain small molecule(s) only.
  Extracting a ligand out of a protein+ligand co-crystal PDB is a
  *different* operation (the receptor-extraction machinery), not this.
- Not changed and confirmed already working: a `.pdb`/`.pdbqt` file as
  the autobox binding-box reference (`--autobox-ligand`) -- `reference_
  box.read_reference_coordinates` already reads PDB/PDBQT coordinates
  (verified on the same teriflunomide file: box computed correctly).

## DD-095 — [PLANNED / NOT IMPLEMENTED] Manual-file CHARMM/CGenFF input for OpenMM (design investigation only)

**Status: OPEN QUESTION, not scoped for implementation.** Raised while
answering a direct question about DD-090: "if a user wants to select
CHARMM/CGenFF files individually instead of pointing at a whole
CHARMM-GUI job directory, which files does OpenMM actually need?" That
investigation is real and is recorded here; the manual-file input mode
itself is explicitly **not** approved for implementation yet. Do not
build this from this entry alone -- it exists to hold the design
questions until someone deliberately answers them, per project-owner
instruction (2026-07-26): "I would treat the manual-mode API as a
separate architectural discussion rather than an extension of DD-090.
If, after designing it carefully, it still looks worthwhile, then
DD-095 can introduce it as a clean, independent capability instead of
incrementally complicating DD-090."

**What the investigation found (real, source-grounded, not
speculative).** The actually-consumed CHARMM/CGenFF input set for
OpenMM (post DD-090's own bug fix above) is five files, not seven:
`complex_pdb` (CHARMM-GUI-patched protein+ligand PDB), `ligand_rtf`+
`ligand_prm` (same content as a raw ParamChem `.str`, CHARMM-GUI's own
split form of it), `cgenff_rtf`+`cgenff_prm` (static, version-pinned,
not ligand-specific -- reusable across every job), plus `lig/*.sdf`
(bond-order reference, substitutable with any correct SDF of the
ligand, e.g. the same `reference_ligand.sdf` DD-083 already uses
elsewhere). Unlike GROMACS's `CGenFFBackend`, which needs only
`ligand.str`+`ligand.mol2` because it reuses Dock2MD's own bundled
`charmm36-feb2026_cgenff-5.0.ff` for everything else, OpenMM's native
path has no bundled non-GROMACS CHARMM36/CGenFF port to fall back on
for the ligand-borrowed atom types, so `cgenff_rtf`/`cgenff_prm` stay
required. `complex_pdb` has **no substitute** -- DD-090's own Evidence
item 3 already proved a plain receptor PDB fails CHARMM36's stricter
residue templates (missing terminal-capping-group error); only a real
CHARMM-GUI "PDB Reader & Manipulator" job produces it.

**Why this is not simply "DD-090 with a shorter file list."** The
project owner's objection, verbatim in substance: a manual-file mode
named `charmm_gui:` is misleading once half its files (`cgenff_rtf`/
`cgenff_prm` from MacKerell/CHARMM-GUI's toppar archive, `ligand_sdf`
from Dock2MD's own pipeline, a hypothetical raw `ligand_str` from
ParamChem directly) no longer originate from a CHARMM-GUI job at all --
the abstraction is "CHARMM assets," not "a CHARMM-GUI project." DD-090's
directory mode also has a real, load-bearing property a five-key manual
mode gives up: one supported layout, almost impossible to misconfigure,
trivial to document, with mismatched ligand names/residue names/CGenFF
versions across files structurally prevented by discovery rather than
left to the user to get right by hand.

**Open questions, to be answered before any implementation, not
assumed:**
- Namespace: does this stay `charmm_gui:` (inaccurate once files no
  longer all come from CHARMM-GUI), become `charmm:`, or
  `charmm_assets:`?
- Ligand input shape: does `.str` become first-class (matching
  `CGenFFBackend`'s own GROMACS-side convention, and removing the
  CHARMM-GUI Ligand-Reader-specific `.rtf`/`.prm` split requirement),
  with `.rtf`/`.prm` kept only as an alternate accepted form? Or the
  reverse?
- Version/compatibility guarding: how does a manual mode prevent a
  user pairing a `cgenff_rtf`/`cgenff_prm` from one CGenFF release
  against a `ligand_str` parameterized against a different one --
  something DD-090's directory mode gets for free (everything comes
  from one CHARMM-GUI job, one coherent version) but five independently
  user-supplied paths do not?
- Scope creep risk, named explicitly by the project owner: today
  `ligand_str`, tomorrow `lig.rtf`/`lig.prm` as an alternate, then
  `lig.ffxml`, then `psf`, then per-field parameter overrides -- each
  reasonable in isolation, but the accumulation is a second,
  independently-evolving input API alongside DD-090's directory mode.
  Any design here must state up front how many ligand-input shapes it
  is prepared to support, not grow one at a time.
- Should discovery stay automatic wherever the input shape allows it
  (e.g. a `lig/` subdirectory convention even in manual mode), rather
  than requiring every path spelled out individually?

**Non-goal for this entry.** No code, no YAML schema, no
`CharmmGuiProject`-equivalent construction path. The one concrete,
approved action from this investigation is the DD-090 bug fix above
(`protein_rtf`/`protein_prm` removed) -- already implemented, tested
(83 targeted tests + full fast suite: 1874 passed, 2 skipped, zero
regressions), and independent of whether this entry is ever acted on.

## DD-096 — [IMPLEMENTED] Native GOLD docking-output support, scoring-function-generic

**Status: DESIGN FREEZE, approved with refinements (2026-07-26).
Implementation follows in a separate commit.** Same discipline as
DD-090: reached from real evidence (one real GOLD 5.3.0 run, PubChem
CID 3152, ChemPLP), not from documentation alone, with verified
behavior kept explicitly distinct from inference. Same philosophy
already established for GNINA (`gnina_parser.py`'s own module
docstring): Dock2MD models the docking engine faithfully rather than
hardcoding one scoring function, and never trusts raw file/filename
order for rank.

**The one binding invariant this entry freezes, verbatim:**

> Parser behavior must be driven entirely by discovered metadata,
> never by an enumerated list of known GOLD scoring functions.

Concretely: no `KNOWN_FUNCTIONS = ["PLP", "GoldScore", "ChemScore", "ASP"]`
list anywhere in the implementation. The scoring function is *found*,
not looked up.

**Mechanism (real, evidence-grounded).** Every `gold_soln_*.sdf` pose
file GOLD writes carries a self-describing SD property tag of the
shape `Gold.<X>.Fitness` -- confirmed real on the sample run:
`Gold.PLP.Fitness = 38.8441`. A generic regex, `Gold\.(\w+)\.Fitness`,
scanned against a pose file's own property block, finds `X` (the
scoring function actually used) with zero hardcoded scoring-function
names. `X` becomes `DockingScore.name`; the value becomes
`DockingScore.value`. `Gold.Version` (also real, per-pose: `5.3.0`)
supplies `engine_version` directly, no external lookup. Two other,
lower-reliability signals also record the scoring function
(`gold.conf`'s `gold_fitfunc_path` key, e.g. `plp`; `bestranking.lst`/
`.rnk`'s own header column names, e.g. `S(PLP)`) -- kept as
cross-checks, never as the primary discovery mechanism, since the SDF
tag is the only one guaranteed present on every pose without also
requiring `gold.conf` to be shipped alongside the output.

**Refinement 1 -- preserve both the short name and the full property
tag.** `DockingScoreRecord` gains one new optional field,
`score_property: Optional[str] = None` (populated only by the GOLD
adapter, `None` for every other engine -- same additive pattern
already established for `raw_scores`/`container_entry`). Holds the
exact matched tag (`"Gold.PLP.Fitness"`), not just the short name
(`"PLP"`) -- real debugging value if GOLD ever ships `Gold.PLP2.Fitness`
or a renamed tag, and lets the manifest state exactly which property
produced a score, not just its short label.

**Refinement 2 -- grouping is not ranking.** GOLD's output shape is
new relative to every existing adapter: one compound's poses are
*separate physical files* (`gold_soln_<ligand-stem>_m<N>_<solution>.sdf`),
the mirror image of Glide's one-file-many-compounds container shape
and different from Vina/GNINA/rDock/AutoDock4's one-file-holds-every-
pose shape. Traced through `interactions_engine.py`'s real call path
(`DockingUnit(path=record.docking_file, entry_index=record.container_entry)`,
built fresh from an already-selected `DockingScoreRecord`) and
confirmed this needs **zero core model changes**: `discover()` returns
one `DockingUnit` per physical `gold_soln_*.sdf` file (`entry_index`
stays `None`, exactly like Vina/GNINA -- `.lnk` files, Windows binary
shortcuts, are never matched by discovery and never depended on for
rank, portability, or anything else); `identify()` extracts a compound
identity from the filename pattern (the part before `_m<N>_<solution>`);
`scan_scores(units)` -- which already receives the *whole batch*, not
one file at a time -- groups units sharing an identity and computes
rank by sorting `Gold.<X>.Fitness` across that group. The explicit
rule, frozen here: **filename-pattern matching only ever establishes
"these files belong to the same compound." It never supplies rank.**
Rank is sorted from the score alone, inside `scan_scores`, after
grouping -- the same two-step discipline (group, then sort) even
though today's other adapters only ever needed the sort step (their
files are pre-grouped by construction, one file = one compound).

**Refinement 3 -- real evidence that raw order is not rank order,
independent of scoring function.** `gold_soln_..._m1_4.sdf` (GOLD's
own original solution index 4) is the actual rank-2 pose (score
37.48); solution index 1 happens to be rank 1 (38.84) -- coincidental,
not structural, confirmed by cross-referencing the real `.rnk` file's
own Mol No column, which lists solutions out of numeric order (1, 4,
6, 2, 8, 7, 9, 10, 5, 3) precisely because it is already sorted by
score, not solution index. This is the same lesson already frozen for
GNINA (`gnina_parser.py`: "Dock2MD NEVER trusts raw MODEL order") and
AutoDock4 (`docking_engine_adapter.py`: "Raw run order is confirmed
empirically NOT to be rank order... never trusting raw file order").
GOLD is now a third, independent confirmation of the same project-wide
invariant: **only the primary docking score determines rank -- never
filename, directory listing, `.lnk` shortcuts, or any other file-
order artifact.**

**Refinement 4 -- decomposition terms are not alternative scoring
functions.** `Gold.PLP.part.hbond`, `Gold.PLP.part.buried`,
`Gold.PLP.Chemscore.Hbond`, etc. are real, confirmed sub-terms of the
*one* selected fitness function's own breakdown -- captured into
`DockingScoreRecord.raw_scores` exactly like GNINA's non-primary
terms, audit-only, never read by ranking/selection logic. These are
conceptually distinct from a genuinely different scoring function
(GoldScore/ChemScore/ASP) being reported alongside ChemPLP -- that
would require GOLD's separate rescoring feature (see Refinement 5),
not the normal per-function breakdown this run already shows.

**Refinement 5 -- rescoring is a real GOLD feature, not implemented
here, but the mechanism already generalizes to it for free.** The
`Gold\.(\w+)\.Fitness` scan is not artificially collapsed to "first
match only" -- it collects every `Gold.<X>.Fitness` tag actually
present in a pose file. On today's real sample there is exactly one
(`Gold.PLP.Fitness`), so `additional_scoring_functions` is `[]` by
honest construction, not by a hardcoded placeholder. If a future real
GOLD run used rescoring (multiple fitness functions evaluated per
pose), the same unmodified mechanism would discover all of them; the
primary is the one matching `gold.conf`'s `gold_fitfunc_path`-derived
prefix (cross-check, per Mechanism above), the rest populate
`additional_scoring_functions` as metadata, never affecting rank. This
is a real, evidence-consistent generalization of the same discovery
mechanism, not speculative code added for a feature that doesn't
exist yet.

**Manifest fields.** `engine = "gold"`, `scoring_function` (`DockingScore.name`,
e.g. `"PLP"`), `scoring_function_property` (`DockingScoreRecord.score_property`,
e.g. `"Gold.PLP.Fitness"`), `primary_docking_score` (the value),
`score_components` (renamed from a generic "raw scores" framing for
GOLD's manifest section specifically, to keep Refinement 4's
distinction visible to a manifest reader), `additional_scoring_functions`
(`[]` today, real per Refinement 5), `engine_version` (`Gold.Version`).

**Ranking semantics.** Rank by the primary (user/GOLD-config-selected)
scoring function only. Additional scores, when present, are exposed
purely as metadata -- never combined into a composite score. This
matches your explicit instruction and the project's existing GNINA/
AutoDock4 precedent (score_selection.py/ranking.py already branch only
on `ScoreDirection`, never on engine identity -- confirmed by
inspection, no new "generic primary-metric" wrapper class needed;
`DockingScore(engine, name, value, direction, units)` already is that
abstraction).

**Explicit honesty clause (verbatim wording frozen here).** Dock2MD
does not claim to "support all GOLD scoring functions." It claims:
scoring-function discovery is generic (Mechanism above); validated
with real ChemPLP output; other scoring functions (GoldScore,
ChemScore, ASP, ...) are expected to follow the same
`Gold.<X>.Fitness` property-tag convention (CCDC's documented,
consistent naming scheme) but have **not** been empirically verified
against a real sample. A second real GOLD run with a different
`gold_fitfunc_path` would upgrade this from "expected" to "confirmed,"
mirroring exactly how DD-090 caveated CHARMM-GUI V3.7 specifically
rather than claiming forward compatibility.

**Explicit non-goals -- deliberately excluded, not silently deferred:**

- **Running GOLD itself.** No `gold_auto`/GOLD binary invocation. This
  is a native-output parser, reading pre-existing output, exactly the
  same boundary GNINA/rDock/AutoDock4 already establish ("no `gnina`
  binary is ever invoked here, only pre-existing output is read").
  GOLD is licensed, GUI-oriented CCDC software; Dock2MD ingests its
  results, the same posture already taken toward Glide.
- **Verifying GoldScore/ChemScore/ASP output shape.** No real sample
  exists yet -- the mechanism is designed to generalize to them, but
  that generalization is inference, stated as such (Honesty clause).
- **Multi-version format stability.** Only GOLD 5.3.0 (this run's own
  `Gold.Version` tag) is validated.
- **Rescoring-feature scanning depth.** `additional_scoring_functions`
  is wired to be real (Refinement 5) but has no real multi-function
  sample to validate against yet.

**Consequences (implementation to follow).**
- New `gold_parser.py`: discovery (`gold_soln_*.sdf` glob, `.lnk`
  filtered out), filename-pattern compound-identity grouping (grouping
  only, per Refinement 2), the `Gold.<X>.Fitness` regex scan, cross-file
  rank computation, `DockingScoreRecord.score_property` population.
- New `GoldEngineAdapter` in `docking_engine_adapter.py`, registered as
  `"gold"` in `_ENGINE_ADAPTERS` -- `entry_index` stays unused
  (`None`), no `DockingUnit`/`DockingPose` model changes required.
- `DockingScoreRecord` gains `score_property: Optional[str] = None`
  (Refinement 1) -- additive, `None` for every other engine, zero
  behavioral change elsewhere.
- `run_manifest.py` gains the GOLD-specific manifest fields listed
  above.
- Real, non-mocked tests against the real sample directory (fixture'd
  the same way `tests/fixtures/cid3152/` already is for CGenFF --
  real GOLD output is licensed content, handled under the same
  licensing-content boundary DD-064C established, not committed
  verbatim if it cannot be redistributed).

**Implementation (2026-07-26).** Built and verified against the real
GOLD 5.3.0/ChemPLP sample directory this entry's investigation used
(discovery, grouping, ranking, and score extraction all confirmed to
reproduce the real run's own `.rnk`-file rank order exactly: solution
order 1,4,6,2,8,7,9,10,5,3). Two small, honest deltas from the design
above, made during implementation for concrete reasons:

- **No separate `additional_scoring_functions` field was added
  anywhere.** Refinement 5's mechanism is real and unchanged (the
  `Gold.<X>.Fitness` scan is never collapsed to first-match-only), but
  rather than a new dataclass field with zero real backing data, a
  second/third `Gold.<X>.Fitness` tag (if GOLD's rescoring feature is
  ever used) lands in the existing `DockingScoreRecord.raw_scores`
  dict under an `alt_score:<name>` key, distinguished from bare
  `<prefix>.<term>` decomposition-term keys by that prefix alone. One
  additive field (`score_property`) was enough to carry the real
  provenance distinction Refinement 1 asked for; a second, wholly
  speculative field for a feature with no real sample yet was judged
  not worth adding ahead of evidence -- if a real rescoring sample
  ever surfaces different needs, promoting `alt_score:` keys to a real
  typed field is a small, evidence-driven follow-up, not a redesign.
- **`engine_version` was added to `DockingScoreRecord` too** (not
  originally listed as a Consequence) -- needed because GOLD's version
  is discovered PER-POSE from the output itself (`Gold.Version`),
  unlike `RunStageDetail.engine_version` (DD-062B), which probes an
  installed binary and only applies to engines Dock2MD actually
  executes. `None` for every other engine, unchanged.
- `InteractionsStageDetail` gained `gold_scoring_function`/
  `gold_scoring_function_property`/`gold_engine_version` (populated in
  `interactions_engine.py` from the first successfully-scanned GOLD
  record -- `gold.conf`'s own scoring function is fixed for a whole
  run, and a sibling-file disagreement is already a scan failure per
  Refinement 2's grouping rule, so "first record" is a safe
  representative for the whole run).
- `SUPPORTED_ENGINES`/`EXECUTION_ENGINES` (`utils.py`) updated exactly
  like Glide's own precedent: `"gold"` added to the former, deliberately
  never to the latter -- `dock`/`run` refuse it via the existing
  `docking_runner.py` registry simply never having a `"gold"` entry,
  no new runtime check needed, matching Glide's existing enforcement
  mechanism exactly.
- Real, non-mocked unit tests (`tests/unit/test_gold_parser.py`, 22
  tests) use synthetic SDF fixtures built from the real run's own
  score VALUES (not the real files themselves -- GOLD's own output is
  CCDC-licensed-tool output, kept out of the repo per the same caution
  `test_charmm_gui_project.py` already established for real CHARMM-GUI/
  CGenFF content, rather than assumed redistributable). Covers: `.lnk`
  exclusion, deterministic discovery, filename-order-is-not-rank-order
  (real values), a non-ChemPLP scoring function discovered with zero
  code changes (the DD's own central claim, exercised directly),
  ambiguous multi-fitness-tag refusal and explicit-primary resolution,
  mol-index-other-than-1 refusal, one-malformed-file-does-not-stop-
  the-batch, inconsistent-primary-within-group refusal, native
  chemistry parsing, and full adapter (`discover`/`identify`/
  `scan_scores`/`parse_pose`) round-trip. A static guard test asserts
  the module source never contains an enumerated scoring-function name
  list, keeping DD-096's frozen invariant checked, not just documented.
  Full fast suite re-run clean after two pre-existing tests (hardcoding
  the old `SUPPORTED_ENGINES` tuple string) were updated to include
  `gold`: 1896 passed, 2 skipped, zero regressions.
- `README.md`/`docs/USAGE.md` (new §9e) updated, leading with the same
  scoring-function-discovery mechanism and the filename-is-not-rank-
  order finding that already anchor every other engine's own section.

**Bug fix, found by a release-readiness audit's own integration test
(2026-07-28), fixed same day.** DD-096's unit tests (`test_gold_parser.py`)
only exercised `scan_gold_scores`/`GoldEngineAdapter` directly -- no test
had ever run a real multi-solution GOLD directory through `build`/
`interactions`'s actual execution layers (`BuildEngine`, `BatchLoader`,
`InteractionsEngine._run_batch`). Writing the first such test
(`tests/integration/test_gold_pipeline.py`) surfaced a real, load-bearing
gap: every layer above `scan_gold_scores` assumed one physical file is
one compound job -- true for every other adapter, false for GOLD by
design (DD-096's own "mirror image" output shape). Concretely:
`BuildEngine.reconstruct()` pointed at a GOLD directory crashed outright
(tried to parse the directory itself as an SD file); `InteractionsEngine`'s
directory/batch path processed each of N sibling files as its own
independent job, each mislabeled at whatever pose was requested rather
than the correct rank-resolved file.

Fixed with a new adapter-declared flag, `identity_shared_across_units`
(`True` only for `GoldEngineAdapter`, mirroring the existing
`container_backed`/`provides_native_chemistry` pattern): (1)
`check_no_duplicate_docking_identities` now takes an
`allow_shared_identity` parameter, becoming a no-op for such an adapter
(many files sharing one identity is GOLD's normal case, not a naming
collision); (2) `BuildEngine._load_single` resolves which sibling file is
rank `pose_number` via the adapter's own `scan_scores` before loading,
when `config.docking` is a directory; (3) `InteractionsEngine.run()` now
always routes an `identity_shared_across_units` engine through
`_run_with_score_selection` (the one path that already correctly grouped
sibling files via `scan_scores`, previously only reached when an explicit
score-selection flag was set) rather than the naive per-unit `_run_batch`
loop; (4) `BatchLoader.jobs()` (the `batch` command) gained a parallel
`_jobs_shared_identity` branch doing the same identity-grouped resolution.
No other adapter's behavior changes (`identity_shared_across_units`
defaults `False` everywhere else). Real fixture reused two already-real,
already-committed pieces of data rather than synthesizing a new one:
`cid3152_ligand.sdf`'s real bond orders/formal charges plus
`expected_complex.pdb`'s real, MD5-verified receptor-pocket coordinates
(confirmed atom-for-atom identical in element order, 57/57 atoms
including explicit hydrogens, before being relied on) -- combined with
the real `Gold.PLP.Fitness` values from the actual GOLD 5.3.0 self-run
already recorded in `test_gold_parser.py`. 8 new integration tests, all
passing; full unit suite (1832 passed, 2 skipped) and a focused 122-test
integration re-run (docking-adapter/reconstruction paths -- MD-subsystem
tests are unaffected by this change and were not re-run) both clean.

## DD-097 — [IMPLEMENTED] `validate-docking`: redocking protocol validation

Standalone `dock2md validate-docking` command: dock the crystallographic
ligand back into its own binding site (autobox computed from
`--crystal-ligand`'s own coordinates, same algorithm `--autobox-ligand`
uses) and report heavy-atom RMSD against the crystal pose for every
returned pose. Deliberately independent of `dock`/`run`/the master
workflow YAML -- redocking validation is an occasional protocol-QC
task, not part of the everyday screening pipeline, so it takes no
`--config` file, ever.

No parallel science: reuses `reference_box.compute_reference_autobox`,
`parser.LigandParser`, `ligand_preparer.discover_ligand_candidates`/
`LigandPreparer`, `docking_runner.get_docking_runner`,
`engine.BuildEngine.reconstruct`, and `chemistry.AtomMapper`/
`CoordinateTransfer` end to end. New module:
`redocking_validation.py`. Output: `docking_results.sdf`,
`complex_all_poses.pdb` (crystal pose as residue `REF`, docked poses as
`P01..PNN` -- opens directly in PyMOL/ChimeraX/VMD, no manual editing),
`validation_report.txt`/`.json`.

**The one binding methodological decision, not obvious from the
original proposal:** PASS/FAIL status is judged from the **top-scored
pose's** RMSD, never the lowest RMSD across all returned poses.
Grading against the lowest-RMSD pose is optimistically biased -- a real
virtual screen never gets to peek at the crystal structure and
cherry-pick whichever pose happens to land closest to it, only the
engine's own top-ranked pose. The lowest-RMSD pose is still reported
(`best_rmsd`/`best_rmsd_pose`), explicitly labeled as an informational
best-case figure, never the status driver. Thresholds (`< 1.0 Å`
excellent, `< 2.0 Å` acceptable, else poor -- the standard redocking-
success convention) are centralized in `constants.py`
(`REDOCKING_RMSD_EXCELLENT_A`/`REDOCKING_RMSD_ACCEPTABLE_A`).

**RMSD symmetry-correction caveat.** Atom correspondence reuses the
existing `AtomMapper`/`ConnectivityMatcher.isomorphism` (name-first,
connectivity-fallback), which returns the first valid graph
isomorphism, not necessarily the global RMSD-minimizing one among
multiple automorphisms -- the same documented limitation `compare`/
`LigandComparator` already carry. Never ambiguous in the common case
(`--crystal-ligand`/`--dock-ligand` pointing at the identical file); a
full automorphism-enumeration minimizer was explicitly scoped out as
disproportionate machinery for this checkpoint.

**Real-binary verification, not just mocked tests.** 23 unit/
integration tests (RMSD math, status thresholds, CLI parsing, and one
end-to-end run against the real `tests/fixtures/cid3152/` fixtures with
only the docking subprocess stubbed). Additionally smoke-tested against
a real `smina` binary and a real co-crystallized ligand pose (extracted
from `examples/protein-ligand-basic/docked_complex.pdb`'s JZ4 HETATM
block): a physically sane result (score -7.25 kcal/mol, RMSD 2.2-2.3 Å,
correctly graded FAIL just over the 2.0 Å cutoff). That run surfaced
one real bug, fixed separately: `LigandParser` rejected `.sd` outright
even though `reference_box.py`/`discover_ligand_candidates` already
treated it as identical to `.sdf` -- fixed in `parser.py`, regression
test added. It also surfaced a real *usage* lesson, not a code defect:
`--crystal-ligand`'s coordinates are trusted directly (autobox + RMSD
reference), so a chemistry-only reference-ligand template with
arbitrary/origin-centered coordinates silently produces a real docking
run against the wrong region of the receptor and an honestly poor
RMSD, rather than a rejection -- documented in `docs/USAGE.md` §8d and
the CLI's own `--crystal-ligand` help text.

**Deferred, not implemented:** a warning (never a hard failure) when
the crystal-ligand's centroid is clearly outside the receptor's own
coordinate range -- would have caught the fixture mix-up above earlier.
No implementation scope decided yet; only raise this again if asked.

## DD-098 — [IMPLEMENTED] `PROVENANCE.md`/`CITATION.txt` generalized to `md run`

`dock2md md run` writes a full machine-readable protocol record to
`run_manifest.json` (`MDStageDetail`: force field, ligand
parameterization backend/version/charge method, solvation, and each
stage's user-declared vs. Dock2MD-derived settings including
thermostat/barostat/timestep/temperature/pressure/duration) but, before
this entry, never rendered any of it for a human -- DD-062B's
`PROVENANCE.md`/`CITATION.txt` (methods-section-ready summary + a plain
software/version/homepage list) existed only for the docking `run`
command's master-workflow path.

**Decision: generalize the existing renderer rather than invent a
second, parallel report format** (a considered and rejected
alternative was a new `simulation_methods.md`). Two documents that
partially overlap would need to stay synchronized indefinitely; one
canonical human-readable-provenance mechanism, extended, does not.
`publication_provenance.write_provenance_markdown`/`write_citation_file`
now accept either a docking-shaped call (`receptor`/`ligands`,
unchanged rendering -- verified byte-identical against all 25
pre-existing DD-062B tests) or an MD-shaped call (`identifier`/
`system_description` instead). `md_run_orchestrator.run_md_workflow`
now populates `dock2md_version`/`provenance` on its `RunManifest` (both
were silently omitted for every MD run before this entry) and writes
`PROVENANCE.md`/`CITATION.txt` alongside `run_manifest.json`,
best-effort (a write failure here never turns an otherwise-successful
MD run into a failure, mirroring the docking side's own contract
exactly).

The auto-generated "Methods summary" paragraph -- explicitly labeled
"edit this paragraph as needed for a manuscript's methods section" --
gains a real MD branch, and a combined docking+MD branch (not reachable
via any single command today, kept for forward compatibility rather
than assuming the two stay mutually exclusive forever). Every value is
read from already-captured `md_stage` fields, never newly computed;
a field genuinely absent (e.g. `derived_parameters` stays `None` for
the OpenMM backend, `ligand_parameterization` stays `None` in apo mode)
is omitted from the sentence, never rendered as a placeholder.

**Verified against real data, not synthetic.** The paragraph text and
every structured field were checked against this project's own
real, committed GROMACS run output
(`examples/protein-ligand-basic/amber/run_output/run_manifest.json`)
and a real apo run's manifest -- not hand-written fixture data. 13 new
tests (`tests/unit/test_dd098_md_provenance.py`); full suite 1828
passed, 2 skipped, zero regressions.

## DD-099 — [IMPLEMENTED] CHARMM-GUI project directory as GROMACS input, via the existing manual CGenFF pipeline

**Status: DESIGN FREEZE, implemented and verified against real data.**
Directly reopens the one item DD-090 explicitly deferred rather than
refused on scientific grounds: "GROMACS consuming `charmm_gui.directory`
... real, plausible future work ... not attempted or verified this
checkpoint" (DD-090's own "Explicit non-goals"). This entry answers it:
`engine: gromacs` + `force_field.family: CHARMM` is now supported,
using the SAME `charmm_gui.directory` schema DD-090 already established
for OpenMM, dispatched to a genuinely different internal pipeline.

**The investigation, not assumed.** The premise going in was "GROMACS
cannot directly consume native CHARMM files, so this isn't possible."
That premise does not survive contact with the actual code and real
CHARMM-GUI output:

* A real CHARMM-GUI "PDB Reader & Manipulator" + "Ligand Reader &
  Modeler" job (`charmm-gui/charmm-gui-8471736604/`, ligand PubChem
  CID 3152) already contains every file the manual GROMACS/CGenFF
  workflow needs: `step1_pdbreader.pdb` (protein+ligand, CHARMM-GUI-
  patched), `lig/LIG.mol2` (57 atoms, byte-for-byte atom-count match
  with `lig/lig.rtf`), and `lig/lig.rtf`+`lig/lig.prm` -- CHARMM-GUI's
  own split form of a ParamChem `.str` stream.
* `cgenff_charmm2gmx.py` (`cgenff_charmm2gmx/cgenff_charmm2gmx.py`,
  Lemkul-Lab, already vendored-by-reference and already driving
  `CGenFFBackend.to_gromacs_topology()` for the manual path) requires
  exactly ONE file combining topology (`RESI ... END`) and parameters
  (a `read para*` line through the next `END`) -- confirmed by reading
  `get_charmm_rtp_lines`/`get_charmm_prm_lines` directly, and confirmed
  against two real ParamChem `.str` files already in this repo
  (`donapezil_Raw/donapezil_Raw.str`,
  `cgenff_charmm2gmx/tests/test_data/jz4.str`), both of which use the
  marker line `read param card flex append`. CHARMM-GUI's split
  `lig.rtf`/`lig.prm` is a pure text-format mismatch against this, not
  a missing-science one.
* `gmx pdb2gmx -ff charmm36-feb2026_cgenff-5.0 -water tip3p` was run
  for real (not assumed) against `step1_pdbreader.pdb`'s protein
  records (ligand stripped by residue name first): 530 residues, 8144
  atoms after hydrogen/terminus generation, terminal patches
  (`NH3+`/`COO-`) applied automatically, total charge -10.000 e, zero
  missing-template errors -- the exact failure mode DD-090 hit on a
  plain PDB via OpenMM never appeared here, because the SAME local
  `charmm36-feb2026_cgenff-5.0.ff` port the manual CGenFF/GROMACS path
  already uses already understands CHARMM-GUI's residue/patch
  conventions.
* One real, confirmed correction found only by inspecting actual file
  content: CHARMM-GUI writes ITS LIGAND as record type `ATOM`, not
  `HETATM` (distinguished only by residue name / segid column,
  confirmed against the real job directory) -- unlike every
  Dock2MD-reconstructed complex, which always uses `HETATM` for its
  docked ligand. Both places that previously assumed "ligand ==
  HETATM" (`_load_docked_mol`'s pose reconstruction,
  `derive_protein_only_receptor`'s protein/ligand split) needed a
  residue-name-based selector as an alternative to the record-type
  check, not a rewrite of either real file to satisfy the other
  convention (rejected explicitly -- see below).

**Decision: a normalization layer, not a second pipeline.**
`md_run_orchestrator.normalize_charmm_gui_for_gromacs(config)` is a
no-op for every combination except `force_field_family == "CHARMM" and
engine == "gromacs"`. In that one case it (1) resolves the ligand's
real residue name from `lig.rtf`'s own `RESI` record (never hardcoded
as `"LIG"` -- `CharmmGuiProject.ligand_resname`, computed lazily so
`resolve_charmm_gui_project` itself stays pure path resolution), (2)
bridges `lig.rtf`+`lig.prm` into the single combined stream
`cgenff_charmm2gmx.py` requires (`cgenff_backend.build_paramchem_stream`,
a pure function -- no chemistry re-derivation, purely the marker-line
concatenation the real `.str` files above already confirmed), and (3)
returns `dataclasses.replace(config, docked_complex_path=...,
reference_ligand_path=..., cgenff_str_path=..., cgenff_mol2_path=...,
cgenff_resname=..., charmm_gui_ligand_resname=...)`. `run_md_workflow`'s
dispatch condition became `force_field_family == "CHARMM" and engine ==
"openmm"` -- GROMACS+CHARMM-GUI now falls straight into the
pre-existing general docked-ligand branch, unmodified, and that branch
never learns a CHARMM-GUI directory was involved.

**Rejected: rewriting the ligand's PDB record type (`ATOM` ->
`HETATM`) to reuse the existing HETATM-based filters unmodified.**
Scientifically inert (no atom/coordinate/bond change) but rejected on
a real, explicit process objection: it relabels a real file's record
semantics purely to satisfy an implementation detail, and a workspace
file later inspected during debugging would misrepresent its own
provenance. Chosen instead: extend the two real call sites to accept
an optional residue-name-based predicate alongside their existing
record-type-based default, changing the definition of "ligand record"
rather than the data.
`derive_protein_only_receptor(complex_path, output_path, *,
ligand_resname=None)` -- `None` (every pre-existing caller) preserves
the exact original `HETATM`/`CONECT` filter; a real resname selects by
residue name instead, still stripping genuine `HETATM` records
defensively (a real CHARMM-GUI job can carry crystallographic
waters/ions as real `HETATM` alongside its `ATOM`-typed ligand).
`_load_docked_mol`'s own HETATM line filter became
`_select_ligand_lines(complex_text, ligand_resname)`, same pattern.
Neither function gained a second implementation; only the ligand-record
definition became a parameter.

**Schema.** `md_workflow_config.py`: `force_field.family: CHARMM` +
`engine: gromacs` requires an explicit `force_field.ff_dir` (GROMACS
has no bundled CHARMM36/CGenFF-5.0 equivalent, same requirement the
manual `"CGenFF"` family already has) -- `engine: openmm` is unaffected
and still rejects `ff_dir` as unknown (`openmmforcefields`' bundled
`charmm/charmm36.xml` needs none). `force_field_policy.py`'s own
`"CHARMM"` policy entry (`pdb2gmx_ff_name="charmm36-feb2026_cgenff-5.0"`,
`Force-switch`/`rvdw_switch_nm=1.0`) already existed, unused, for
exactly this case -- built ahead of this entry, activated by it.

**Verified against real data end-to-end, not unit tests alone.** A
real `MDWorkflowConfig` (`family="CHARMM"`, `engine="gromacs"`) was
built directly against the real `charmm-gui-8471736604/` fixture (no
YAML shortcuts) and driven through
`normalize_charmm_gui_for_gromacs` -> `_load_docked_mol` ->
`CGenFFBackend.parameterize`/`to_gromacs_topology` (real
`cgenff_charmm2gmx.py` subprocess) -> `derive_protein_only_receptor` ->
`PreparationEngine.prepare` -> `ExecutionPolicy.build_gromacs_plan`.
Result: protein extracted correctly (8150 ATOM lines, ligand-record
filter confirmed working), ligand parameterized and converted (net
charge 0.0, real `.itp`/`.prm`/`.top`/`_ini.pdb`), topology merged,
system solvated and neutralized (declared receptor charge -10.0 ->
actual system charge 0.0 after ion addition), and a fully validated
GROMACS execution plan produced (every Type B protocol check passing,
`force_field_family='CGenFF'` -- the correct, accurate label: GROMACS
consumes the SAME underlying CGenFF science regardless of whether it
arrived via a CHARMM-GUI directory or manual `.str`/`.mol2` files,
mirroring DD-090's own framing of "CHARMM" and "CGenFF" as one
science, two input pipelines). Full unit suite: 1815 passed, 2
skipped, zero regressions.

**Deferred, deliberately, to release validation rather than treated as
a merge blocker:** one complete `mdrun` (EM/NVT/NPT/production) through
this path. Preparation-stage verification above already exercises
every line of code this entry touched (normalization, ligand-record
selection, protein extraction, parameterization, topology merge,
solvation, execution-plan generation); `mdrun` itself exercises GROMACS
integrators/thermostats/barostats, which are identical regardless of
how the input arrived and are not re-validated by this entry's own
changes.

**Consequence.**

* `charmm_gui_project.py` gains `ligand_mol2` (glob-discovered like
  `ligand_sdf`) and `resolve_charmm_ligand_resname`/`ligand_resname`
  (relocated from a private `openmm_backend.py` helper to the one
  shared, engine-neutral home both backends now use).
* `cgenff_backend.py` gains `build_paramchem_stream` (pure function,
  no file I/O).
* `md_receptor_extraction.derive_protein_only_receptor` and
  `md_run_orchestrator._load_docked_mol` each gained an optional
  residue-name-based ligand-record selector alongside their existing
  default.
* `md_run_orchestrator.normalize_charmm_gui_for_gromacs`, called once
  at the top of `run_md_workflow`, is the only new orchestration
  surface -- no new `elif` branch anywhere in the dispatch itself.
* `md_workflow_config.py`'s `family: CHARMM` + `engine: gromacs`
  refusal is relaxed to "requires `force_field.ff_dir`."

## DD-100 — [IMPLEMENTED] Complete the core post-MD analysis suite

**Status: CLOSED.** Slice 1 (thermodynamics + interaction-occupancy
reporting), Slice 2 (PCA, residue covariance, DCCM), Slice 3 (ligand
COM displacement -- ligand dihedral evolution explicitly DEFERRED OUT
of this entry to DD-101, a real provenance/atom-correspondence gap, not
a scheduling delay), Slice 4 (DSSP), Slice 5 (hierarchical RMSD
clustering), and the closing observational-summary/capability-matrix
work are all IMPLEMENTED. Raised by the project
owner relaying an external ("ChatGPT") proposal to build out
comprehensive post-MD trajectory analysis, then narrowed through two
rounds of back-and-forth into a concrete, dependency-audited scope.
Framing that survived the discussion, verbatim in substance: "Dock2MD
does not have an analysis deficiency. It has an analysis completeness
deficiency" -- DD-068 already built a real, engine-independent
analysis engine (`AnalysisEngine`, `structural_analysis.py`,
`trajectory_interactions.py`); this entry is about finishing that
suite, not starting one.

**What already exists (DD-068, DD-070), reconfirmed by investigation
before scoping this entry:** RMSD, RMSF, radius of gyration, and SASA
(`structural_analysis.py`), plus per-frame PLIP interaction-persistence
fingerprints (`trajectory_interactions.py`) covering hydrogen bonds,
hydrophobic contacts, salt bridges, pi-stacking, pi-cation, and water
bridges as PLIP interaction *types* -- already time-resolved, just not
yet broken out into per-residue-pair occupancy tables. DD-068 itself
named `pca`, `clustering`, `mmpbsa`, and `dssp` as explicit, deliberately
deferred capability strings (`AnalysisEngine._DEFERRED_CAPABILITIES`)
that raise `AnalysisError` rather than silently no-op.

**Why the deferred items turn out to be easy, not hard.**
`MDAnalysis==2.10.0` is already a mandatory pinned dependency and
covers PCA (`MDAnalysis.analysis.pca`), DCCM/covariance (derivable from
the same aligned-coordinate machinery `RMSFAnalyzer` already builds),
and DSSP (`MDAnalysis.analysis.dssp`, itself a thin wrapper -- the
actual gap is that its backing package, `pydssp`, is not yet a Dock2MD
dependency). `scipy` is already pinned and sufficient for hierarchical
RMSD clustering. `rdkit` is already a mandatory dependency (confirmed:
`pyproject.toml` line 88, `environment.yml` line 15), so ligand
dihedral/rotatable-bond analysis needs no new dependency either.
Thermodynamics (temperature, pressure, density, energies, box
size/volume) needs no library at all -- every `gmx mdrun` already
writes this to its `.edr` file; `gmx energy` extracts it the same way
`SASAAnalyzer` already wraps `gmx sasa`.

**Scope, confirmed with the project owner across two rounds:**

*Tier A -- new analyzers, all using dependencies already pinned or
about to be added for this entry:*
- PCA / essential dynamics (`MDAnalysis.analysis.pca`)
- Covariance matrix (derived alongside PCA)
- DCCM (dynamic cross-correlation matrix; custom, built on the same
  aligned-Ca-coordinate path `RMSFAnalyzer` already uses)
- DSSP secondary-structure evolution (`MDAnalysis.analysis.dssp`) --
  **requires adding `pydssp`** as a new mandatory dependency; approved
  explicitly ("small, pure-Python... I wouldn't defer it just to avoid
  one lightweight dependency")
- Clustering -- **hierarchical RMSD clustering built on
  `scipy.cluster.hierarchy` + `scipy.spatial.distance`**, deliberately
  *not* `MDAnalysis.analysis.encore` + scikit-learn. Explicit,
  strongly-held rejection: adding scikit-learn "for one feature" makes
  Dock2MD depend on MDAnalysis and scikit-learn's APIs jointly, forces
  the dependency on every user even if they never cluster, and
  contradicts the project's existing discipline of keeping the
  dependency footprint focused. Implementation shape agreed: RMSD
  distance matrix -> hierarchical/Ward or average linkage -> medoid
  representative-frame selection -> per-cluster population/statistics,
  with clustering method, linkage, and RMSD cutoff exposed and
  recorded for reproducibility (sketch: `analysis.clustering.method`,
  `.linkage`, `.rmsd_cutoff`, `.representative`), matching how MD
  papers actually report clustering methodology.
- Thermodynamics via `gmx energy` on the existing `.edr`: temperature,
  pressure, density, potential/kinetic/total energy, box
  dimensions/volume. **Explicit engine-independence caveat, surfaced in
  review rather than discovered later:** this one Tier A item is
  GROMACS-only as scoped. `gmx energy` reads a `.edr` file that only
  GROMACS produces; OpenMM has no `.edr` and reports thermodynamic
  state through its own `StateDataReporter` mechanism, which is not
  currently wired into this project's OpenMM backend at all. Every
  other Tier A/Tier B item operates on `PreparedTrajectory`'s
  `.gro`+`.xtc` Universe, which both engines already produce
  identically -- thermodynamics is the one exception to the
  "analysis sits above the engine layer" invariant this entry
  otherwise holds to. Resolution for DD-100: ship GROMACS-only, refuse
  clearly (not silently) if requested against an OpenMM run; wiring
  OpenMM's `StateDataReporter` output into the same capability is an
  explicit open follow-up, not assumed solved by this entry.
  **Confirmed before implementation:** this is not actually a new
  exception carved out of an otherwise engine-independent
  `AnalysisEngine` -- `md_run_orchestrator.py` already gates the entire
  analysis stage on `engine == "gromacs"` and skips it outright for
  OpenMM (pre-existing, separately-tracked gap: OpenMM's own
  PBC-wrapping isn't built yet, so running RMSD/RMSF against an
  unwrapped `.dcd` "could be silently wrong, not merely incomplete" --
  the orchestrator's own stated reasoning). `thermodynamics` is
  therefore safe to add to `DEFAULT_CAPABILITIES` alongside RMSD/RMSF/
  Rg/SASA -- every default capability today already only ever runs
  under `engine == "gromacs"` in practice.
- Ligand COM displacement over the trajectory
- Ligand dihedral evolution (rotatable bonds via `rdkit`) -- included
  since rdkit is already mandatory; would otherwise have been deferred
  as "useful but not as fundamental as PCA/DCCM/DSSP"

*Tier B -- reporting improvements on data already computed, no new
analyzers:*
- Per-residue-pair, per-interaction-type occupancy tables (hydrogen
  bonds, salt bridges, hydrophobic contacts, pi-stacking, water
  bridges) derived from the existing `TrajectoryInteractionAnalyzer`
  fingerprints -- currently collapsed into an aggregate persistence/
  retention percentage; this exposes the same underlying data at
  finer grain, matching how researchers actually want it presented
  (`Donor / Acceptor / Occupancy` style tables, not just "5 H-bonds")
- An observational narrative summary section in the markdown report.
  Deliberately **observational, not interpretive** wording, per
  DD-063D's existing distinction between reportable Type C uncertainty
  and unsupported scientific claims: "RMSD reached a stable plateau
  after approximately 8 ns," not "simulation equilibrated." Every
  generated sentence must be traceable to a specific computed
  threshold/statistic, not a judgment call the report asserts on
  Dock2MD's own authority.
- An analysis-capability matrix in user-facing docs (which analyses
  run in apo vs. protein-ligand mode, per engine) -- documentation
  only, not a code change.

*Explicitly out of scope for DD-100 (deserve their own DD, each
introduces new external tooling and its own design considerations,
named directly by the project owner):* MM/PBSA, MM/GBSA, binding-pocket
volume/flexibility (mdpocket, POVME), free-energy landscape, Markov
state models, dynamic network analysis.

**Analyzer convention, made explicit rather than newly invented.**
DD-068's existing analyzers (`structural_analysis.py`) already follow
one consistent, if informal, shape: a frozen `XxxSeries`/`XxxProfile`
dataclass holding the real structured result, an `XxxAnalyzer.run()`
class method producing it from a `PreparedTrajectory`, and a
`write_xxx_csv()` free function. Every Tier A analyzer in this entry
follows the same three-part shape. Deliberately **not** introducing a
formal `Analyzer` base class/protocol for this -- nothing else in the
codebase uses one, the convention is already followed consistently by
hand across four analyzers, and a new abstraction whose only job is to
enforce a pattern already being followed is exactly the kind of
premature structure this project avoids elsewhere.

**Slice 1 -- IMPLEMENTED, real, tested.** The first vertical slice
proposed and confirmed with the project owner: thermodynamics
extraction + interaction-occupancy reporting + report integration +
integration tests, in one milestone, deliberately choosing the two
lowest-architectural-risk items first (pure extraction/aggregation, no
new scientific algorithm) to prove the reporting pipeline absorbs new
analyzers before attempting PCA/DCCM/DSSP/clustering.

* `thermodynamics_analysis.py` (new): `ThermodynamicsAnalyzer.run()`
  wraps real `gmx energy` against the production stage's `.edr`,
  following the exact same "list real available items first, never
  assume/hardcode" discipline `list_ndx_groups` already established --
  confirmed necessary, not just stylistic consistency: a **real bug**
  was caught here before it shipped. `gmx energy` writes its `.xvg`
  columns sorted by ascending term number, not by the order terms were
  typed at the selection prompt; the first implementation parsed
  columns in request order and silently mislabeled every value (a real
  test run showed "Temperature" holding potential-energy-sized numbers
  like -725351). Fixed by decoupling the real GROMACS column order
  (`ordered_by_number`, used only for parsing) from `_TARGET_TERMS`'s
  own readable order (used only for `series.terms`/CSV-column
  labeling). Verified for real afterward: Temperature ~299.5 K, Density
  ~1000.85 kg/m^3, Volume/Box-X-Y-Z all physically sensible, against a
  real completed production `.edr`.
* `ThermodynamicsAnalyzer` refuses clearly (`AnalysisError`, message
  names "GROMACS-only") when no `.edr` exists for a run -- verified
  directly against a fake OpenMM-shaped `SimulationRun`.
* `interaction_occupancy.py` (new): `compute_interaction_occupancy`
  aggregates `TrajectoryInteractionResult`'s existing per-frame PLIP
  fingerprints into (residue, interaction_type) occupancy fractions --
  zero new PLIP calls, zero new analyzer; `TrajectoryInteractionAnalyzer`
  stays the single source of truth. Occupancy is relative to frames
  actually analyzed (`len(result.frame_indices)`), not the trajectory's
  raw frame count, since `frame_stride` may have skipped frames.
* `analysis_engine.py`: `thermodynamics` added to `DEFAULT_CAPABILITIES`
  (confirmed safe before adding -- `md_run_orchestrator.py` already
  gates the entire analysis stage on `engine == "gromacs"`, so this is
  not a new GROMACS-only exception among otherwise-engine-independent
  defaults, it's consistent with every existing default capability
  today); `AnalysisResult` gains `thermodynamics`/`interaction_occupancy`
  fields, both `None` when not requested (same "never a fabricated
  empty placeholder" discipline every other field already follows).
* `analysis_report.py` gains a "Thermodynamics" section (mean/min/max/
  final-frame per term) and an "Interaction Occupancy by Residue"
  table (top 15 by occupancy fraction) -- both restate already-computed
  numbers only, no new interpretive claims, per this module's own
  captioning invariant.
* Tests: `tests/unit/test_thermodynamics_analyzer.py` (energy-term-
  listing regex against real `gmx energy` output text, production-
  incomplete refusal, no-`.edr`/GROMACS-only refusal),
  `tests/unit/test_interaction_occupancy.py` (occupancy-fraction
  correctness, sort order, empty-trajectory edge case, CSV writers),
  and `tests/integration/test_analysis_engine_real.py` extended (not
  duplicated) to assert `thermodynamics`/`interaction_occupancy` on the
  same real production run its existing default-capabilities test
  already exercises. Full fast suite (`-m "not slow"`): 1952 passed, 2
  skipped, zero regressions. Slow real-pipeline suite
  (`test_analysis_engine_real.py`, real ACPYPE + real GROMACS
  em/nvt/npt/production): 5 passed.

**Slice 2 -- IMPLEMENTED, real, tested.** Grouped per the project
owner's own reasoning: "DCCM and PCA both build on covariance
information, so implementing them together will likely reduce
duplicated work." All three share one alignment helper
(`dynamics_analysis._aligned_universe`), mirroring `RMSFAnalyzer`'s own
real, confirmed "alignment must happen first" finding.

* `dynamics_analysis.py` (new): `PCAAnalyzer` (`MDAnalysis.analysis.pca`,
  computed against an already-aligned in-memory copy with `align=False`
  to avoid a redundant second alignment; reports the top-N components'
  per-frame projections plus the full variance/cumulated-variance
  spectrum), `ResidueCovarianceAnalyzer` (direct `cov[i,j] =
  mean_frames(dot(dr_i, dr_j))` over aligned Ca fluctuation vectors --
  not reconstructed from PCA's truncated eigenbasis, since that would
  only approximate it), `DCCMAnalyzer` (same covariance, normalized to
  [-1, 1], the standard Ichiye/Karplus convention). Scope decision:
  residue-residue (Ca) covariance/DCCM, not the full atomic 3N x 3N
  matrix PCA operates on internally -- the residue-reduced form is what
  published DCCM heatmaps and covariance figures actually show, and is
  the tractable form to write as a CSV.
* Real, hands-on verification against a real 101-frame apo production
  trajectory before wiring into `AnalysisEngine`: PCA's cumulated
  variance for the top 3 components was ~29.5%/39.7%/45.5%; DCCM's
  diagonal was exactly 1.0 and its range fell within [-1, 1]; residue
  covariance's own units checked out (Angstrom^2/100 -> nm^2).
* `analysis_engine.py`: `pca` removed from `_DEFERRED_CAPABILITIES`
  (DD-068's own module docstring anticipated exactly this: "a future
  checkpoint adds a real analyzer class and moves the name into" the
  active registry); `pca`/`covariance`/`dccm` added to
  `DEFAULT_CAPABILITIES` -- all three are ligand-independent (well-
  defined for apo trajectories) and cheap (MDAnalysis-only, no
  subprocess), so defaulting them on carries no new cost class beyond
  what RMSD/RMSF already impose.
* `analysis_report.py` gains "PCA (Essential Dynamics)", "Residue
  Covariance", and "DCCM" sections -- variance-explained percentages,
  highest-self-variance residue, and most-correlated/anti-correlated
  residue pair, all restatements of already-computed extrema (same
  pattern RMSF's own "most mobile" line already established), no new
  interpretive claims.
* Tests: `tests/unit/test_dynamics_analysis.py` (hand-computable
  synthetic covariance/DCCM correctness -- co-moving residues, 
  orthogonal-fluctuation residues, DCCM diagonal/bounds), and
  `tests/integration/test_analysis_engine_real.py` extended to assert
  real PCA/covariance/DCCM output against the same real production run
  its existing tests already exercise. Full fast suite: 1955 passed, 2
  skipped, zero regressions. Slow real-pipeline suite: 5 passed.

**Slice 3a (ligand COM displacement) -- IMPLEMENTED, real, tested.**
Reference-frame decision confirmed with the project owner before
implementation: ligand COM is measured after aligning the trajectory
to the PROTEIN (`"protein and backbone"`, matching `RMSDAnalyzer`'s own
default selection), never the ligand itself -- removes whole-system
translation/rotation so reported motion reflects the ligand's real
movement relative to the protein (binding-site drift), the same "fit
first, then measure" convention `RMSDAnalyzer`/`RMSFAnalyzer` already
use. Displacement is reported relative to one reference frame's COM
(RMSD-style single scalar time series), not raw absolute coordinates
alone.

* `ligand_dynamics.py` (new): `LigandCOMAnalyzer.run()` -- ligand-
  required (undefined for apo, alongside `sasa`/`interaction_persistence`),
  cheap (MDAnalysis-only, no subprocess), added to `DEFAULT_CAPABILITIES`
  and `_LIGAND_REQUIRED_CAPABILITIES` as `ligand_com`.
* Verified for real against a real 26-frame protein-ligand production
  trajectory before wiring in: displacement starts at exactly 0.0 nm at
  the reference frame, real values stay small and bounded (max ~0.109
  nm) for a ligand that stays bound, as expected.
* `analysis_report.py` gains a "Ligand Center-of-Mass Displacement"
  section (mean/max/final-frame, same pattern as RMSD's own section).
* Tests: `tests/unit/test_ligand_com_analyzer.py` (apo refusal), and
  `tests/integration/test_analysis_engine_real.py` extended to assert
  real ligand COM output (including the "reference frame is exactly
  0.0 displacement from itself" sanity check) against the same real
  production run its existing tests already exercise. Full fast suite:
  1956 passed, 2 skipped, zero regressions. Slow real-pipeline suite: 5
  passed.

**Slice 3b (ligand dihedral evolution) -- BLOCKED, real gap found
before writing any code, not assumed away.** Dihedral evolution needs
real bond connectivity (rotatable bonds) for the ligand -- geometry
alone (a `.gro`-sourced `Universe`, which every other analyzer in this
project already establishes has no bond-order information) is not
enough. Investigated before implementation, not assumed: **no existing
path from `PreparedSystem`/`AnalysisEngine.run()`'s parameters reaches
a bond-order-correct RDKit `Mol` for the ligand today.** The one place
in the entire codebase that builds one (`md_run_orchestrator.
_load_docked_mol`'s `AllChem.AssignBondOrdersFromTemplate(template,
raw_mol)` against a user-supplied reference SDF) is local to
orchestration, consumed immediately by `backend.parameterize(...)`, and
never attached to the `PreparedSystem`/`PreparationProvenance` this
analyzer would receive.

A second, independent problem exists even once a Mol is reached: atom
correspondence between an independently-loaded reference SDF's atom
order and the trajectory's own atom order (from GROMACS topology
generation, e.g. ACPYPE/CGenFF, which is not guaranteed to preserve
RDKit's canonical atom order or even atom count after `AddHs`) is not
established anywhere in this codebase today -- `trajectory_interactions.py`
sidesteps this entirely by letting PLIP/OpenBabel do its own geometric
bond perception rather than needing an authoritative external mapping.
Getting this wrong would be a silent, wrong-dihedral-atoms correctness
bug of the same real severity as Slice 1's `gmx energy` column-ordering
bug.

**Decision (project owner, verbatim in substance): this is not one
analyzer's problem, it's a provenance problem.** Two options were
raised (thread a new field through `PreparationProvenance`, or an
explicit caller-supplied parameter on `LigandDihedralAnalyzer.run()`
mirroring `chemistry_basis`/`ligand_source`'s existing precedent) --
both were rejected as premature, because both only solve the
*availability* problem (reaching a Mol at all) and neither solves the
*identity* problem (proven atom correspondence between that Mol and
the trajectory), which is the actually dangerous half. Ligand dihedral
evolution is explicitly **DEFERRED OUT of DD-100** to **DD-101**
("Chemistry-aware ligand analyses" -- a `CanonicalLigand` concept:
RDKit `Mol` + verified atom mapping to the simulation topology +
provenance + identifiers, solved once rather than per-analyzer, so
dihedrals/torsions/conformer RMSD/pharmacophore evolution all consume
the same validated object later). DD-100 itself does not implement
ligand dihedrals and does not block on DD-101 being resolved.

**Slice 4 (DSSP secondary structure) -- IMPLEMENTED, real, tested.**
**Corrects DD-100's own original scoping note before implementing,
rather than carrying an unverified assumption forward:** the note
above said DSSP "needs `pydssp` added to `pyproject.toml`/
`environment.yml`." Checked directly before writing any code --
`MDAnalysis==2.10.0` (already a mandatory, pinned dependency) vendors
its own rewritten copy of the `pydssp` v0.9.0 algorithm
(`MDAnalysis.analysis.dssp.pydssp_numpy`), used automatically; the
external `pydssp` package is only needed if a caller explicitly opts
into importing it, which this project does not. **No new dependency
was added.**

* `dssp_analysis.py` (new): `DSSPAnalyzer.run()` -- per-frame DSSP
  code (H/E/-/etc.) for every residue, via `MDAnalysis.analysis.dssp.DSSP`.
  Unlike RMSF/PCA/covariance/DCCM, needs no prior trajectory alignment
  -- DSSP classifies each frame's backbone geometry independently, not
  a fluctuation relative to other frames.
* `dssp` removed from `_DEFERRED_CAPABILITIES`, added to
  `DEFAULT_CAPABILITIES` (ligand-independent, well-defined for apo
  trajectories too).
* Verified for real against a real 101-frame apo production trajectory
  before wiring in: 163 real residues (matching the trajectory's own
  real Cα count exactly), 3 real DSSP codes observed (H/E/-), overall
  composition ~61% helix / ~32% coil / ~7% strand for this system.
* `analysis_report.py` gains a "DSSP Secondary Structure" section
  (selection, residue/frame counts, overall H/E/- composition
  percentages -- a restatement of already-computed counts, no new
  interpretive claims).
* Tests: `tests/integration/test_analysis_engine_real.py` extended to
  assert real DSSP codes (constrained to the real DSSP alphabet) and a
  real selection-guard refusal against the same real production
  trajectory its existing tests already exercise; the pre-existing
  `test_analysis_engine_deferred_capability_raises` test (which
  targeted `"dssp"` specifically) is updated to target `"clustering"`
  instead, since `dssp` is no longer deferred. Full fast suite: 1956
  passed, 2 skipped, zero regressions. Slow real-pipeline suite: 5
  passed.

**Slice 5 (hierarchical RMSD clustering) -- IMPLEMENTED, real, tested.**
Built exactly per the confirmed rejection above: `scipy.cluster.
hierarchy` + `scipy.spatial.distance`, no scikit-learn/encore.

* `clustering_analysis.py` (new): `ClusteringAnalyzer.run()` --
  pairwise best-fit RMSD distance matrix over Cα coordinates
  (`MDAnalysis.analysis.rms.rmsd(..., superposition=True)`, no prior
  trajectory alignment needed since each pairwise comparison
  superposes independently), average-linkage hierarchical clustering
  (`scipy.cluster.hierarchy.linkage`), flat clusters via `fcluster`
  with a configurable `rmsd_cutoff_nm`/`linkage_method`, medoid
  (summed-distance-minimizing member) representative-frame selection
  per cluster, cluster population/fraction reporting, and one
  representative-frame PDB exported per cluster (the real medoid
  frame, never a recomputed/averaged structure).
* `clustering` removed from `_DEFERRED_CAPABILITIES` but deliberately
  **NOT** added to `DEFAULT_CAPABILITIES` -- a new `_OPT_IN_CAPABILITIES`
  set instead, since `rmsd_cutoff` has no universal, scientifically
  defensible default (DD-063D). `AnalysisEngine.run()` gained
  `clustering_rmsd_cutoff_nm`/`clustering_linkage_method` kwargs so a
  caller can override both, recorded on the result for reproducibility.
* Verified for real against a real 101-frame apo production trajectory
  before wiring in: pairwise RMSD over all 101 frames computed in
  ~0.07s (cheap enough for the direct O(n^2) approach, no
  approximation needed); average-linkage + a 0.06 nm cutoff produced
  29 real, non-degenerate clusters (sizes from 1 to 9 members); medoid
  selection resolved correctly per cluster.
* `analysis_report.py` gains a "Hierarchical RMSD Clustering" section
  (selection/linkage/cutoff, cluster count, top-10 clusters by
  population with their representative frame index).
* Tests: `tests/unit/test_clustering_analysis.py` (confirms `clustering`
  is absent from `DEFAULT_CAPABILITIES` and is a known, non-deferred
  capability), and `tests/integration/test_analysis_engine_real.py`
  gains a dedicated `test_analysis_engine_clustering_capability` (real
  cluster assignments/populations/representative-frame validity/PDB
  export/report text against the same real production trajectory).
  Also fixed the pre-existing `test_analysis_engine_deferred_capability_raises`
  test a second time -- it had been retargeted to `"clustering"` in
  Slice 4 as the one remaining deferred capability, which this slice
  then made real; now targets `"mmpbsa"`, the one still genuinely
  deferred capability. Full fast suite: 1958 passed, 2 skipped, zero
  regressions. Slow real-pipeline suite: 6 passed.

**Closing work -- IMPLEMENTED. DD-100 is now CLOSED.**

* **Observational narrative summary.** A new `## Summary` section,
  rendered first in `analysis_report.py`'s output (before the detailed
  per-metric sections), restating only quantities already computed
  elsewhere in the same `AnalysisResult` -- modular by construction:
  each line is gated on its own capability's field being non-`None`,
  so an apo run gets no ligand-COM/interaction lines, a run without
  clustering gets no cluster line, etc., rather than emitting
  placeholder text for something not run. The one genuinely inferential
  piece -- "did RMSD/Rg stabilize" -- uses an explicit, disclosed
  heuristic (`_STABILITY_CUTOFF_FRACTION = 0.25`: compare the second
  half of the series' own standard deviation against the series' full
  range) stated in the code as exactly that, a simple rule, not a
  scientific claim of equilibration. Every sentence is immediately
  followed by the numbers that produced it (e.g. "second-half std X nm
  vs. full-range Y nm"), keeping DD-063D's captioning invariant intact
  even for this most interpretation-adjacent piece of the report.
* **Analysis capability matrix**, `docs/USAGE.md`'s `md run` section --
  transcribed directly from `analysis_engine.py`'s own capability sets
  (`DEFAULT_CAPABILITIES`/`DEFAULT_APO_CAPABILITIES`/
  `_LIGAND_REQUIRED_CAPABILITIES`/`_OPT_IN_CAPABILITIES`/
  `_DEFERRED_CAPABILITIES`), not an independent judgment call. **One
  correction made before publishing the table, not assumed:** a
  proposed matrix draft showed most analyses available under
  `engine: openmm` -- checked against `md_run_orchestrator.py` first,
  which confirmed the entire analysis stage is gated on `engine ==
  "gromacs"` and skipped outright for OpenMM today (not selectively per
  capability). The published table states this plainly ("GROMACS only"
  in every row) rather than the more optimistic but currently false
  per-capability breakdown.
* Tests: `tests/unit/test_analysis_report_summary.py` (stability-note
  wording for a settling vs. non-settling series, summary omits lines
  for capabilities not run, summary includes exactly what was
  computed), and `tests/integration/test_analysis_engine_real.py`
  extended to assert the real report contains a `## Summary` section
  positioned before the detailed sections. Full fast suite: 1962
  passed, 2 skipped, zero regressions. Slow real-pipeline suite: 6
  passed.

**Final DD-100 scope, as actually delivered:** RMSD/RMSF/radius of
gyration/SASA/interaction persistence (DD-068, pre-existing) plus
thermodynamics, interaction occupancy, PCA, residue covariance, DCCM,
ligand COM displacement, DSSP, hierarchical RMSD clustering, and an
observational report summary (all DD-100). Ligand dihedral evolution
is the one item explicitly carried forward, as its own entry, to
DD-101 -- not a gap in this entry, a deliberate scope boundary.

## DD-101 — [PLANNED / NOT IMPLEMENTED] Chemistry-aware ligand analyses (design investigation only)

**Status: OPEN QUESTION, not scoped for implementation.** Raised
directly out of DD-100 Slice 3b (ligand dihedral evolution): that
investigation found the ligand-dihedral gap wasn't really about
dihedrals at all, it was a **provenance problem** -- two independent
sub-problems the project owner named explicitly:

1. **Availability.** No path from `PreparedSystem`/`AnalysisEngine.run()`
   reaches a bond-order-correct RDKit `Mol` for the ligand today. The
   only place one is ever built (`md_run_orchestrator._load_docked_mol`,
   via `AllChem.AssignBondOrdersFromTemplate` against a user-supplied
   reference SDF) is local to orchestration and discarded immediately
   after parameterization.
2. **Identity -- the more serious half.** Even given a Mol, there is no
   established, verified atom correspondence between that Mol's atom
   order and the trajectory's own atom order (from GROMACS topology
   generation, e.g. ACPYPE/CGenFF, not guaranteed to preserve RDKit's
   canonical order or atom count after `AddHs`). Getting this silently
   wrong produces a plausible-looking but scientifically incorrect
   dihedral trace -- the same severity class as DD-100 Slice 1's real
   `gmx energy` column-ordering bug, except undetectable by inspection
   (a wrong energy value looks obviously wrong; a wrong dihedral-atom
   mapping does not).

**Why this deserves its own DD rather than folding into DD-100.**
Per [[feedback_dd_bugfix_vs_feature_separation]]'s own established
discipline: when an investigation surfaces both an immediate,
narrowly-scoped fix and a larger feature/architecture question, fix
the narrow thing (DD-100 Slice 3a, ligand COM, already shipped) and
write the larger question up separately rather than folding it into a
DD that's otherwise closeable. Two options were considered and both
explicitly rejected as premature for exactly this reason:

* Thread a new `reference_ligand_path`-shaped field through
  `PreparationProvenance` at prep time -- solves availability only,
  widens `PreparedSystem`'s shape without resolving identity.
* An explicit `reference_ligand_path` parameter on
  `LigandDihedralAnalyzer.run()` itself, mirroring
  `trajectory_interactions.py`'s existing `chemistry_basis`/
  `ligand_source` precedent ("NOT invented here", caller-supplied,
  never re-derived) -- narrower blast radius, same gap: still doesn't
  solve identity.

Both are premature because they'd ship a capability whose numeric
output could be silently wrong in a way nothing in the pipeline would
catch or even flag as uncertain.

**The concept this entry exists to hold open, not yet designed:**
a `CanonicalLigand` (or equivalently-scoped) object -- an RDKit `Mol`
with correct bond orders/stereochemistry, PLUS a verified atom mapping
to the simulation topology, PLUS provenance (where the chemistry came
from) and identifiers, resolved once rather than reinvented per
analyzer. Once it exists, ligand dihedral evolution, torsion analysis,
conformer-vs-conformer RMSD, and pharmacophore evolution over a
trajectory would all consume the same validated object rather than
each analyzer separately (and separately incorrectly) solving atom
correspondence.

**Open questions, to be answered before any implementation, not
assumed:**
- How is atom correspondence actually verified, not just assumed? (By
  atom name matching between the reference SDF/mol2 and the GROMACS
  topology's own atom names, which GROMACS/ACPYPE/CGenFF preserve
  through parameterization? By a graph-isomorphism/substructure match
  against the topology's own inferred connectivity? Some combination,
  with an explicit, loud failure mode when they disagree?)
- Where does `CanonicalLigand` get constructed and by whom -- at
  preparation time (attached to `PreparedSystem`/`PreparationProvenance`,
  available for free at analysis time) or at analysis time (caller-
  supplied, narrower blast radius but a burden repeated per caller)?
  DD-100's own two rejected options each picked one side of this without
  resolving identity; this entry needs to actually decide it once
  identity is solved, not before.
- Does this generalize across backends (ACPYPE/GAFF2 vs. CGenFF vs.
  OpenFF vs. CHARMM-GUI/CGenFF), each of which may order/rename atoms
  differently after parameterization -- one verification strategy for
  all of them, or a per-backend adapter?
- Scope boundary, named explicitly up front (same discipline DD-095's
  own "scope creep risk" section applied): does this entry cover only
  what's needed for ligand dihedral evolution, or does it deliberately
  design for the full list above (torsions, conformer RMSD,
  pharmacophore evolution) from the start? Stating this up front avoids
  the same incremental-scope-creep risk DD-095 flagged for its own
  manual-file CHARMM input question.

**Non-goal for this entry as written.** No code, no `CanonicalLigand`
class, no schema change to `PreparedSystem`/`PreparationProvenance`.
Ligand dihedral evolution remains out of DD-100's scope and is not
implemented by any other means (e.g. a quick geometry-only
approximation) as a substitute while this entry is open.

## DD-102 — [IMPLEMENTED] Generic (engine-independent) pose input for `build`/`batch`

**Status: DESIGN FREEZE, implemented and real-verified.** Raised
directly out of real user testing: `dock2md build -r 3HTB.pdb -d
JZ4.sdf -l Conformer3D_COMPOUND_CID_12570.sdf -o complex.pdb
--overwrite` failed with "Unable to parse pose" because the default
`--engine vina` only accepts `.pdbqt`, and no other adapter
(`smina`/`gnina`/`autodock4`/`rdock`/`gold`/`glide`) accepts a plain
ligand pose that didn't actually come from that specific tool. The
attempted input was a real co-crystallized ligand pose (JZ4, from PDB
3HTB) with separate reference chemistry -- exactly the shape `build`
is conceptually meant to reconstruct, but every current `--engine`
value assumes docking-tool provenance the file doesn't have.

**The premise being examined.** `build`'s actual dependency is:

```
pose coordinates + reference chemistry -> reconstructed complex
```

not:

```
pose file produced by a specific docking engine -> reconstructed complex
```

Every existing adapter conflates "which file format" with "which tool
produced it" (e.g. `.sdf` is accepted only if it carries `gold`'s or
`rdock`'s own score tags). Real users routinely have a valid pose with
none of that provenance -- a co-crystallized ligand (this entry's
motivating case, JZ4 from PDB 3HTB), a CHARMM-GUI-prepared structure,
a PyMOL/ChimeraX/MOE/Discovery Studio/Maestro export, an MD-snapshot
ligand, or a manually edited pose. None of these are "the CHARMM-GUI
case" specifically -- CHARMM-GUI is one motivating workflow among
several equally real ones, and this entry should not be read as
solving only that one. Currently none of them have an accepted path
into `build`/`batch` at all -- users must either hand-convert to
`.pdbqt` or bypass `build` entirely via `md run`'s
`docked_complex_path` (which already accepts a plain complex PDB via
`ComplexLigandParser`, `parser.py` line ~1132, but only for that one
command).

**Proposed shape (not yet built).** A new pseudo-engine,
`--engine generic`, distinct from the seven tool-specific adapters --
not a docking engine, a pose-source adapter for poses that lack
docking-engine provenance. **Engine-specific adapters remain the
preferred path whenever engine-native metadata (scores, multi-pose
ranking, SD tags, etc.) is actually available; `generic` is the
fallback for coordinate-only or chemistry-defined poses that don't
have that metadata, not a replacement for `vina`/`gold`/`gnina`/etc.**

The internal split is **chemistry-driven, not extension-driven**: the
generic adapter uses the best chemistry actually present in the
supplied pose, and only falls back to reference-ligand reconstruction
when the pose doesn't carry enough of its own. A `.sdf` or `.mol2`
file is not a reliable proxy for "has real chemistry" -- either format
can just as easily be a bare-coordinates dump (Open Babel conversion
with bonds stripped or guessed, a coordinates-only export) as a fully
bonded structure (a PubChem/RDKit-authored SDF, a real crystallographic
MOL2). The first implementation will likely still *detect* this by
inspecting the parsed molecule (e.g. RDKit sanitization succeeding
with meaningful bond orders/valences present, vs. only guessed/absent
bonds) rather than by trusting the extension outright, with a plain
`.pdb` file being the one format that can be assumed coordinates-only
without inspection (PDB has no bond-order representation at all):

- **Chemistry-defined pose** -- the file's own bonds are usable
  (mirrors `gold`/`rdock`'s `provides_native_chemistry = True` path):
  load directly via RDKit, no bond-order recovery needed, `-l` becomes
  optional (verification-only, not required).
- **Coordinates-only pose** (always true for `.pdb`; possible for a
  bonds-stripped `.sdf`/`.mol2`) -- feeds the *same* non-native-
  chemistry pipeline `vina`/`smina`/`gnina`/`autodock4` already use
  (`AtomMapper`/`CoordinateTransfer`/`BondOrderPreserver` against
  `-l/--ligand`'s reference SDF/MOL2), reusing `ComplexLigandParser`'s
  existing ligand-HETATM auto-detection for the PDB case. `-l` becomes
  REQUIRED for this sub-case, exactly as it effectively already is for
  the PDBQT-based engines in `md` mode.

**Explicit scope boundary.** A generic pose carries no docking score.
This is fine for `build` (reconstructs exactly the one file given) and
`batch` (reconstructs every file in a directory, no ranking implied).
It is NOT fine for anything that ranks or gates on score --
`rank`, `screen`, `dock --score-threshold`, `interactions
--top-percent`. Those commands should reject `--engine generic`
outright with a clear error (the same pattern already used to reject
`--gnina-score` for non-GNINA engines), not silently degrade by
treating "no score" as "score 0" or similar.

**`interactions` is explicitly OUT of the first implementation**, even
in its non-ranking (no `--top-percent`) form. Not rejected forever --
"is interaction analysis meaningful without docking provenance"
deserves its own answer once the generic adapter itself exists and has
real usage, not a decision bundled into introducing the adapter. First
implementation is `build`/`batch` only; every other command (including
`interactions` without `--top-percent`) rejects `--engine generic`
until a future entry deliberately extends it.

**Open questions, not yet resolved:**

- Exact `DockingEngineAdapter` Protocol shape for `discover`/
  `identify`/`scan_scores` when there is no score and (for a
  single-conformer PDB) no multi-pose concept at all -- does
  `scan_scores` return empty `DockingScoreRecord`s with `score=None`,
  or does the Protocol need widening to make "no score" a first-class,
  explicitly-typed state rather than a sentinel value?
- `--pose` selector semantics for a generic multi-record SDF/MOL2
  (legitimate: someone's own non-Dock2MD-supported docking method
  dumping multiple poses with no engine tags) vs. a single-conformer
  PDB (only pose `1` is meaningful -- what should requesting `--pose 2`
  do here: hard error, or silently no-op)?
- Exact detection rule for "chemistry-defined vs. coordinates-only"
  on a `.sdf`/`.mol2` file -- what specific RDKit-observable signal
  (bond orders all present and non-default/guessed, successful
  sanitization, valence checks, something else) is trustworthy enough
  to decide automatically, vs. what should just require an explicit
  user override flag if detection is ambiguous.
- Documentation consequence: `Dock2MD Command Reference.md`'s current
  `-d, --docking` row ("Docking-output file (format per `--engine`)")
  would need to state the provenance distinction explicitly (docking-
  tool output vs. generic pose), since a real user (and a real LLM
  reading the same doc) produced exactly the failing command this
  entry is about.

**Implementation, real-verified.** `generic_parser.py` (new module:
`discover_generic_files`/`identify_generic_file`/`scan_generic_scores`/
`parse_generic_pose`), `GenericPoseEngineAdapter` in
`docking_engine_adapter.py`, `POSE_SOURCE_ENGINES` (`utils.py`,
`SUPPORTED_ENGINES + ("generic",)`) used only by `BuildConfig`'s own
`--engine` validation (`_validate_engine` gained an `allowed` parameter,
default unchanged for every other config) -- `InteractionsConfig`/
`ScreenConfig` keep validating against plain `SUPPORTED_ENGINES`
unchanged, and the CLI's own `--engine` `choices` list only widened for
`build`/`batch`, so `interactions`/`screen`/`rank`/`dock` reject
`--engine generic` at the argparse layer itself, confirmed directly
(`dock2md interactions --engine generic` -> `error: argument --engine:
invalid choice: 'generic'`).

**One real correctness finding made only by testing against real
files, resolved before considering this done, not shipped as originally
proposed:** the frozen design's chemistry-detection rule ("a real bond
table present means this pose's own chemistry is trustworthy") was
INSUFFICIENT on its own. A real heavy-atom-only ligand SDF (`JZ4.sdf`,
2-propylphenol extracted from a PDB's own HETATM records: 10 atoms, 10
bonds, confirmed via direct inspection) has a complete bond table but
zero explicit hydrogens -- trusting it directly would have silently
produced a hydrogen-less complex, reintroducing the exact heavy-atom-
only defect class DD-082/083 already found and fixed elsewhere in this
codebase. The shipped rule requires BOTH a non-empty bond table AND at
least one explicit hydrogen atom (`ligand.total_atom_count >
ligand.heavy_atom_count`) before trusting a `.sdf`/`.mol2` pose's own
chemistry directly; a file that fails either check falls through to the
same coordinates-only + `-l/--ligand` reconciliation path a plain
`.pdb` pose uses. This resolves one of this entry's own open questions
(the exact RDKit-observable detection signal) rather than leaving it
open.

Real end-to-end verification, not just unit tests: against the
project's own already-verified `examples/protein-ligand-basic/`
fixture, `--engine generic` correctly (a) extracted `docked_complex.pdb`'s
co-crystallized ligand via `ComplexLigandParser` reuse and produced a
real visualization-mode complex; (b) loaded `reference_ligand.sdf`
directly as chemistry-defined (22 atoms, 22 bonds, hydrogens present)
with zero `-l` needed, through the real MD reconstruction pipeline
(hydrogen optimization, real complex written). A separate real attempt
-- reconciling the heavy-atom-only `JZ4.sdf`/PDB-derived pose against
an independently-authored reference SDF via the existing, UNMODIFIED
`AtomMapper` -- surfaced a genuine PRE-EXISTING limitation, not a
regression from this entry: `AtomMapper`'s reference-SDF atom names are
synthetic and index-based (`f"{symbol}{i+1}"`, from `LigandParser.
_parse_sdf`), and a real deposited PDB's own atom names (e.g. `C4`,
`OAB`) can coincidentally string-collide with a handful of those
synthetic names at the wrong physical atoms; `AtomMapper`'s own
correctness safeguard (refuse rather than guess when a name match
contradicts positional/graph evidence) then correctly refuses the whole
mapping rather than silently using a wrong correspondence. This is a
general `AtomMapper` behavior that predates this entry and could
equally affect any engine's position-only pose paired with an
unluckily-named reference -- explicitly OUT OF SCOPE to fix here
(`AtomMapper` is shared, sensitive, unmodified code affecting every
existing engine; DD-102's own frozen text commits to reusing it as-is).
Recorded as a known, real limitation, not swept under the rug.

15 new unit tests (`tests/unit/test_generic_parser.py`), full suite
1847 passed (up from 1832), 0 regressions. `Dock2MD Command
Reference.md`'s `-d, --docking`/`--engine`/`-l` rows updated to state
the provenance distinction explicitly -- the documentation consequence
this entry's own open questions flagged.

**Still explicitly open, unresolved, left for a future entry if ever
needed:** `--pose` selector semantics for a genuinely multi-record
generic `.sdf`/`.mol2` (this implementation requires pose `1` always,
raising clearly for anything else); whether `interactions` (even
without `--top-percent`) ever gets `--engine generic` support.

## DD-103 — [INVESTIGATION / NOT SCOPED] Robust atom correspondence independent of atom naming

**Status: design investigation only. Goal is to EVALUATE, not to fix.**
This entry may legitimately conclude that `AtomMapper`'s current
behavior is already the safest available, and that leave some
pose/reference pairings requiring atom names from a shared source --
that is an acceptable outcome, not a failure to resolve this entry.

**Deliberately NOT part of DD-102.** DD-102 (generic pose input) is
closed as implemented and correctly scoped. The failure that surfaced
while testing it was found on a REAL `AtomMapper` code path that
predates DD-102 entirely and is shared by every position-only-pose
engine (`vina`/`smina`/`gnina`/`autodock4`, and now `generic`) -- it is
a property of the mapping algorithm itself, not of how a pose without
docking-engine provenance is ingested. Folding it into DD-102 would
have tied a narrow, already-well-scoped feature to an open-ended
algorithmic question.

**The real failure observed (concrete grounding, not hypothetical).**
Reconciling `examples/protein-ligand-basic/docked_complex.pdb`'s
real, deposited JZ4 ligand pose (real PDB atom names: `C4`, `C7`,
`C8`, `C9`, `C10`, `C11`, `C12`, `C13`, `C14`, `OAB`) against
`examples/protein-ligand-basic/reference_ligand.sdf`'s independently-
authored chemistry (synthetic, file-order atom names:
`LigandParser._parse_sdf`'s `f"{symbol}{i+1}"` convention, i.e. `C1`
through `C9`, `O10`) raised `MissingHeavyAtomError`. Root cause,
confirmed by reading `AtomMapper.map()` directly (`chemistry.py`),
not guessed:

1. `_map_by_name` finds 4 matches by pure string coincidence -- `C4`,
   `C7`, `C8`, `C9` appear in BOTH atom-name sets, but do NOT refer to
   the same physical ring positions (one set is the ligand's real
   deposited PDB numbering, the other is an arbitrary running index
   assigned by whichever tool wrote the reference SDF). The other 6
   reference atoms (`C1`, `C2`, `C3`, `C5`, `C6`, `O10`) have no name
   match at all.
2. `_positional_fallback` computes the correct file-order pairing (the
   heavy-atom element sequence is identical, 9×C then O, on both
   sides -- this WOULD be the right correspondence), but rejects it
   outright because it disagrees with the 4 coincidental name matches
   from step 1 (its own documented safety rule: "only trust positional
   order if it agrees with every name match already found").
3. `_graph_fallback` (3D-geometry-perceived connectivity) is subject to
   the identical cross-check against the same 4 coincidental name
   matches, and is rejected for the same reason.
4. All three strategies exhausted -> `MissingHeavyAtomError`, even
   though the correct correspondence was actually computable (step 2
   had it) and consistent with real chemistry.

**AtomMapper's current matching hierarchy and refusal conditions, as
they exist today (grounded directly in `chemistry.py`, not assumed):**

| Stage | Signal | Refuses (returns `None`/excludes) when |
|---|---|---|
| 1. Name match | Exact, case-insensitive atom-name string equality | A pose name is duplicated (ambiguous) -- excluded from lookup, not raised. A reference name is duplicated and matches a docking atom another reference atom already claimed -- raises `DuplicateAtomNameError` (malformed reference, not a naming quirk). |
| 2. Positional fallback | File order, only for atoms stage 1 left unmatched | Atom counts differ; element sequence (order) differs at all; OR (this entry's finding) ANY existing name match from stage 1 disagrees with what positional order implies -- even a single coincidental one. |
| 3. Graph fallback | 3D-geometry-perceived connectivity (`rdDetermineBonds`) vs. reference's own declared bonds, isomorphism search | Atom counts/element composition differ; RDKit bond perception fails; no valid isomorphism exists; OR (same finding) ANY existing name match from stage 1 disagrees with the connectivity-based match. |
| (none succeed) | -- | Raises `MissingHeavyAtomError`, naming the reference atoms that never resolved. |

Element-mismatch and reference-side duplicate-name checks (both
distinct from the finding above) already fail loudly and correctly --
not in question here.

**The real question, framed as this entry's own three sub-questions
(per the discussion that opened this entry), not yet answered:**

1. **Is a coincidental exact-name match actually reliable evidence at
   all**, or is it more precisely "reliable only when both files were
   produced by tools that share a naming convention" -- a precondition
   currently assumed implicitly, never checked? If two independently-
   authored files can produce accidental string collisions (confirmed
   real above), a bare string match may deserve a WEAKER evidentiary
   status than positional/graph agreement, not an automatically
   stronger one that vetoes them.
2. **Can a coincidental collision be distinguished from a genuine one
   deterministically** -- for example, requiring a supermajority of
   name matches to agree with a candidate positional/graph mapping
   before treating disagreement as disqualifying, rather than letting
   a single hold-out veto an otherwise-consistent, chemically-sound
   correspondence? Or is any such threshold itself an unprincipled
   heuristic this project's own "never guess" discipline should
   reject?
3. **If no deterministic answer survives scrutiny, is failing fast
   (today's behavior) actually correct**, and the real fix belongs
   elsewhere -- e.g. a clearer error message that names the specific
   colliding atoms and suggests renaming/re-preparing one input, or
   documentation warning that reference-ligand and docking-pose atom
   naming should come from a consistent source when possible?

**Explicit non-goal for this entry as written.** No code. No new
heuristic. No change to `AtomMapper`'s refusal behavior. This entry
does not presume the answer is "make the mapper more permissive" --
per this project's standing discipline (favor explicit failure and
reproducibility over best-effort reconstruction), the correct
resolution may simply be recording precisely why this pairing cannot
be resolved safely, with a better error message, and leaving the
refusal in place.

**Validation-scope conclusion, round 1 (2026-07-29) -- SUPERSEDED, kept
for history.** An initial pass hypothesized this was a provenance
problem specifically fixable by sourcing the reference ligand from the
RCSB Chemical Component Dictionary (CCD) instead of PubChem, and
classified DD-103 as C (workaround exists, not a blocker) on that
basis. **This was empirically falsified the same day** -- see below.

**Validation-scope conclusion, round 2 (2026-07-29) -- current.**
Direct testing (not inference) against two real systems:

1. Re-ran the exact `examples/protein-ligand-basic/docked_complex.pdb`
   + `reference_ligand.sdf` pairing through `dock2md build --engine
   generic` -- reproduces the identical `MissingHeavyAtomError`
   described above, right now, in the shipped example.
2. Downloaded a fresh, real 1IEP (Abl kinase) + the RCSB CCD "ideal
   SDF" for its ligand STI (imatinib) and ran the same reconstruction
   -- also fails: `Missing docking heavy atoms: C3, N5, C8, N12, N20,
   ...` (16 of 37 heavy atoms).

Root cause of the round-1 hypothesis's failure, confirmed by reading
`parser.py::_parse_sdf` directly: it assigns every SDF-sourced
reference ligand a **synthetic, file-order atom name**
(`f"{symbol}{i+1}"`) regardless of the file's origin, because a plain
SDF/V2000 atom block has no atom-name field to read in the first
place. A CCD "ideal SDF" download is exactly as exposed to this as a
PubChem export -- **CCD sourcing does not change the mechanism at
all.** (For contrast: MOL2 does carry a real per-atom name field,
`parser.py::_parse_mol2` reads it directly rather than synthesizing
one -- but no CCD MOL2 export could be obtained for STI during this
test to verify whether MOL2's names would actually match the PDB's
deposited HETATM names in practice; this remains unverified, not
claimed as a fix.)

**What does provably avoid the problem, confirmed by reading
`engine.py::_reconstruct_md`:**

```python
if parsed.ligand is None and parsed.docking_pose.chemistry is not None:
    ligand = HydrogenOptimizer(parsed.docking_pose.chemistry).optimize()
else:
    mapping = AtomMapper(parsed.ligand, parsed.docking_pose).map()
```

If no separate `-l` reference is supplied and the docking pose's own
chemistry is already trusted (`DockingPose.chemistry is not None`),
`AtomMapper` is never invoked -- there is only one atom-identity space,
nothing to reconcile. This is real for engines with
`provides_native_chemistry = True`: **rDock/rxDock, Glide, GOLD**
(`docking_engine_adapter.py`). It is NOT available for Vina/smina/
GNINA/AutoDock4 -- their PDBQT output carries no bond-order information
at all, so those engines always require a separate `-l` reference and
therefore always route through `AtomMapper`.

**Revised framing: two distinct reconstruction paths, not "some
engines vs. others" as a list.**

```text
Path 1 -- Native chemistry (rDock/rxDock, Glide, GOLD)
  engine output already carries chemistry -> AtomMapper skipped -> success

Path 2 -- Position-only (Vina, smina, GNINA, AutoDock4, generic-without-
          bonds+H)
  pose coordinates + separate reference SDF -> AtomMapper -> failure possible
```

Path 1 is healthy -- code-proven, classification **C**, no residual
claim needed. Path 2 is where the DD-103 failure mode actually lives,
and it is also the path most VAL-003..006 acquisitions will realistically
exercise, since Vina/smina/GNINA/AutoDock4 are the open-source,
always-available engines. Rather than a per-engine C/D split, the more
precise statement is: **the validation campaign's methodology now
depends on which reconstruction path a given role exercises.** Path 1
roles are validated by using that path; Path 2 roles carry a real,
**currently unresolved limitation for reconstruction workflows
requiring AtomMapper reconciliation** -- not a blanket product failure,
but an open question this investigation has now narrowed to the
algorithm itself, having eliminated the two most plausible
input-provenance explanations (PubChem naming, then CCD naming) by
actually testing both and finding both false.

**How to apply to VAL-003..006 acquisition (`docs/VALIDATION_CORPUS.md`
§1):** prefer a native-chemistry engine (Path 1) and omit `-l` where the
role doesn't specifically require Vina/smina/GNINA/AutoDock4; where a
Path-2 engine is used, treat a `MissingHeavyAtomError` as an expected
possible outcome to record (success or failure both count as real
DD-103 evidence for whether Path 2 validates cleanly), not something to
route around by trying a different reference-ligand source -- round 2
of this investigation already showed that doesn't work.

This conclusion does not resolve DD-103's three sub-questions above,
and does not authorize any `AtomMapper` change -- it establishes that
Path-1 roles do not need those questions answered first, while Path 2
remains open, pending either a real successful Path-2 validation run
or a future decision to investigate `AtomMapper` itself. The
investigation's question has sharpened from "is there a naming issue"
to: **can `AtomMapper` deterministically reconcile a position-only pose
with independently authored reference chemistry, or does this
reconstruction model have an inherent limit** -- that reframing is the
concrete outcome of this round, not a conclusion in itself.

**DD-103A (2026-07-29) -- can graph-isomorphism uniqueness alone
answer this? Tested. No -- not merged, kept as a real experimental
result.**

Feasibility analysis (round 3) established that `ConnectivityMatcher
.isomorphism()`'s single-hit backtracking search never checks whether
the isomorphism it returns is the *only* one satisfying element +
adjacency constraints -- a decidable graph property, not a heuristic:
continue the search past the first hit; either a second, structurally
distinct solution exists or it doesn't. This was implemented (a
`detect_ambiguity` parameter, wired only into `AtomMapper
._graph_fallback`; `LigandComparator`'s use of `isomorphism()` is
untouched, `detect_ambiguity` defaults to `False`), tested (5 new unit
tests against hand-built adjacency graphs -- unique isomorphism
accepted, symmetric/ambiguous isomorphism refused only when
`detect_ambiguity=True`, budget exhaustion before a second solution
can be ruled out treated as "unconfirmed -> refuse", never "assume
unique"), and then run against the full real regression suite.

**Real result: it broke a real, previously-passing production test.**
`tests/integration/test_pdbqt_companion_chemistry.py::test_real_end_to
_end_companion_pairing_via_run_engine` -- a genuine Vina docking run of
CID 3152 (donepezil) against its own real receptor, reconciled via the
DD-043 companion-chemistry path -- started raising
`MissingHeavyAtomError` where it previously succeeded. Traced directly
(not inferred): donepezil's two methoxy substituents (`O2`/`O3`,
`C27`/`C28`) share identical `(element, degree, neighbor-element)`
signatures, and a real second, fully valid graph isomorphism swapping
them was confirmed to exist (reproduced twice with independent real
Vina runs, not a single anomalous result). This is not a contrived
symmetric toy molecule -- a pair of methoxy/methyl/halogen substituents
is one of the most ordinary motifs in medicinal chemistry.

**Conclusion: graph-topology uniqueness (element + connectivity alone,
no bond order, no aromaticity, no stereochemistry, no 3D geometry
beyond building the adjacency graph in the first place) is not an
expressive enough model to answer this question for real drug-like
ligands.** The previous single-hit behavior wasn't wrong because it
stopped too early -- it was masking the fact that the graph-only
representation itself routinely admits more than one valid
correspondence for ordinary substituent patterns, information that
*does* exist elsewhere in what Dock2MD already has available (bond
order, aromaticity, stereochemistry, the pose's real 3D coordinates)
but is discarded before this check ever runs. Rejecting a large,
ordinary class of real ligands on this basis is a real practical cost,
not a theoretical one, and this implementation is intentionally NOT
merged to `main` -- it is preserved as-is on branch
`experiment/dd103-graph-uniqueness` (commit `8413910`) as real
evidence of a disproved approach, not thrown away.

**DD-103B (open, follow-on, refined 2026-07-29) -- can graph
automorphisms be deterministically classified as chemically
inconsequential vs. genuinely ambiguous, using invariants already
present in the reference molecule?** Refined from a broader "does
geometry help" framing to a sharper one, after a real observation made
while evaluating a *different* mechanism (see below): if two distinct
isomorphisms exist between the same reference graph and the same pose
graph, composing one with the inverse of the other is necessarily an
automorphism of the reference graph itself -- so every case
`_graph_fallback`'s `detect_ambiguity` would refuse is, by
construction, a case of the reference having an internal symmetry, not
an arbitrary unresolved conflict. Whether that symmetry is chemically
harmless is a separate, checkable question: **does the automorphism
also preserve connectivity, bond order, aromaticity, and
stereochemical assignments?** If yes, swapping the two atoms produces
an identical molecule and there is no real ambiguity to refuse over. If
no, it's a genuine, correctly-refused ambiguity. This is a
graph-theoretic classification question, not a heuristic -- but it is
still unanswered/unimplemented, and should be tested against the
donepezil/CID3152 case (and a real counter-example, if one can be
found, where an automorphism does NOT preserve one of these invariants)
before any implementation is attempted.

**Real observation motivating this refinement (2026-07-29, evaluating
a SEPARATE, already-shipped mechanism, not `AtomMapper`):**
`md_run_orchestrator.py::_load_docked_mol` (used by `dock2md md run`'s
"complex" mode -- this is what VAL-002's real successful run actually
used, independent of `chemistry.py`/`AtomMapper` entirely) reconciles
reference chemistry onto an existing complex's ligand coordinates via
RDKit's `AllChem.AssignBondOrdersFromTemplate`, not `AtomMapper`. Tested
directly against `tests/fixtures/cid3152/expected_complex.pdb`
(donepezil) + `cid3152_ligand.sdf`: RDKit logs `WARNING: More than one
matching pattern found -- picking one` (4 automorphic matches,
confirmed via `GetSubstructMatches(template, template)`), silently
picks one, and produces the chemically correct result (SMILES matches
the reference exactly) -- because the ambiguity is exactly the
methoxy-pair automorphism above, which is chemically inconsequential.
**This is a real, currently-unmonitored gap in already-shipped,
production code**: `_load_docked_mol` never logs or checks this
warning, so there is currently no way to distinguish "silently picked
a harmless automorphism" from "silently picked a genuinely wrong
match" for some future ligand. Flagged, not fixed -- this is a
bug-fix-shaped observation about existing code, separate from DD-103B
itself, and separate from whether `_load_docked_mol`'s mechanism
should ever be promoted to a public standalone command (an idea
raised and explicitly NOT adopted this round -- characterize the
existing mechanism's safety margin before exposing it, not after).

**Status: `AtomMapper`/`ConnectivityMatcher` on `main` are unchanged
from before this round.** No code merged. DD-103 remains an open
investigation; DD-103B (refined above) is its current frontier, parked
deliberately -- not to be picked up without an explicit go-ahead.

**Housekeeping amendment (2026-09-09) -- DD-217 narrowed where the
`AssignBondOrdersFromTemplate` caveat still applies.** The status above
was accurate when written, but it predates DD-217. The primary
`restore_ligand_chemistry_from_complex` path now enumerates every
topological isomorphism with `GetSubstructMatches(..., uniquify=False)`,
checks candidate mappings against template-anchored chiral volumes, and
ranks the surviving mappings by stereocentre consistency, atom-name
concordance, and RMSD. It therefore no longer delegates the primary
mapping decision to `AssignBondOrdersFromTemplate`'s silent single-match
choice. The residual DD-103B caveat is narrower, not erased: if the
explicit enumeration finds zero matches, the last-resort fallback still
calls `AssignBondOrdersFromTemplate`, where an automorphism ambiguity can
still be resolved silently. The module and `prepare-complex` docstrings
now state that current boundary instead of repeating the pre-DD-217
whole-path claim. This amendment changes documentation only; it does not
authorize or implement the parked DD-103B investigation.

---

## DD-104 — [IMPLEMENTED] `dock2md prepare-complex`: standalone ligand-chemistry restoration for an existing complex

**Status: implemented, real-tested.** Exposes a mechanism that already
existed internally (`md_run_orchestrator.py::_load_docked_mol`, used by
`dock2md md run`'s complex mode) as its own standalone CLI command,
for users whose starting point is "I already have a protein-ligand
complex with a correct binding pose" rather than "I have a bare pose
that needs reconciling against a docking engine's own conventions" --
the distinction DD-103's investigation surfaced between `build`'s
`AtomMapper` path and `md run`'s `AssignBondOrdersFromTemplate` path.

**Deliberately NOT `AtomMapper`.** Reuses RDKit's
`AllChem.AssignBondOrdersFromTemplate` exactly as `md run`'s complex
mode already used it -- no new reconstruction algorithm, no change to
`chemistry.py`, no change to `build`'s or `md run`'s existing behavior.

**Interface:**

```bash
dock2md prepare-complex \
    -c complex.pdb \
    -l reference_ligand.sdf \
    -o prepared_complex.pdb \
    [--ligand-resname RESNAME]
```

`--ligand-resname` mirrors `md run`'s own CHARMM-GUI accommodation
(ligand written as plain `ATOM` records, distinguished only by residue
name, rather than `HETATM`).

**Refactor (shared code, not duplicated):**
- `md_run_orchestrator.py::_load_docked_mol`'s chemistry-restoration
  body moved, unchanged, into a new shared module,
  `ligand_chemistry_restoration.py`
  (`restore_ligand_chemistry_from_complex`); `_load_docked_mol` is now
  a thin wrapper calling it. `dock2md md run`'s behavior is unchanged
  -- confirmed by the full non-slow unit suite (1852 passed) and the
  targeted `md_run`/`md_receptor_extraction`/`orchestrator` subset (453
  passed) both before and after.
- `md_receptor_extraction.py::derive_protein_only_receptor`'s ligand-
  line filter extracted into a small, separately-testable
  `filter_out_ligand_lines`, reused by `complex_preparation.py` to
  build the output's protein-only portion. Same behavior, same
  function still calls it internally.

**Real correctness finding made during implementation (not part of the
original internal mechanism, needed here because this command must
write a standalone, self-consistent complex file):** `Chem.AddHs(mol,
addCoords=True)` does not give newly added hydrogens any
`AtomPDBResidueInfo` at all -- confirmed directly against the real
3HTB + JZ4 files (every added hydrogen came back as residue `UNL 1`
instead of `JZ4 A 167`). `md run` never surfaced this because it never
writes a merged complex PDB -- the ligand mol goes straight to
parameterization as its own isolated file. `prepare_complex` fixes
this by copying each new hydrogen's residue identity from the one
heavy atom it's bonded to, before writing the output.

**Real end-to-end verification:** run against the user's own original
bug-report files (`3HTB.pdb` + `Conformer3D_COMPOUND_CID_12570.sdf`,
the same pair that produced the very first `dock2md build` failure
that eventually led to DD-102/DD-103) -- succeeds, writes a complex
with the protein preserved verbatim and JZ4 fully hydrogenated under
consistent residue identity. 5 new unit tests
(`tests/unit/test_complex_preparation.py`), real RDKit-embedded
chemistry throughout, covering the happy path, the CHARMM-GUI-style
`--ligand-resname` path, and three error cases (missing complex,
missing reference, mismatched chemistry) -- all passing.

**Explicit non-goals, per this entry's own scope:** does not
investigate, characterize, or change anything about DD-103B. If
`AssignBondOrdersFromTemplate` hits the graph-automorphism ambiguity
DD-103B describes, current behavior (RDKit silently picks one match)
is unchanged -- a `# TODO(DD-103B)` comment marks this in
`ligand_chemistry_restoration.py` and `complex_preparation.py`,
pointing at future work rather than implementing anything now. Does
not touch `chemistry.py`/`AtomMapper`, does not change `build`'s
behavior, does not implement symmetry/automorphism detection.

---

## DD-105 — [IMPLEMENTED, exclusion logic superseded by DD-107] Automatic ligand-residue detection for complex-based ligand-chemistry restoration

**Update (DD-107):** the hand-picked exclusion list described in this
entry (`STANDARD_RESIDUES`/`METALS`/`COFACTORS`/`WATER_RESIDUES`) was
replaced by delegation to `identify_receptor_bound_ligand`'s more
rigorous, PLIP-`biolip_list`-backed detector -- see DD-107. The
interface (`detect_ligand_residue`/`resolve_ligand_resname`, the three
callers, the `LigandDetectionError` type) is unchanged; only the
detection logic underneath improved.

**Status: implemented, real-tested.** A direct follow-up to DD-104,
raised by the same user who tested `prepare-complex` against a real
file (`3HTB.pdb` + a co-crystallized JZ4, chain A, residue 167):
requiring `--ligand-resname JZ4` on every invocation is unnecessary
when the complex has only one real candidate. Extended to `dock2md
md run`'s complex mode too, once inspection showed it shared the
identical gap through the same underlying code
(`ligand_chemistry_restoration.py`, extracted under DD-104): with no
`charmm_gui_ligand_resname` given (every non-CHARMM-GUI real complex),
`_load_docked_mol` previously treated **every** `HETATM` line in the
file as "the ligand" -- a complex carrying a bound metal or a
crystallization additive (SO4, GOL, ...) alongside the real ligand
would have silently had all of them concatenated into one
`AssignBondOrdersFromTemplate` call. DD-075 documents this mode as
`[IMPLEMENTED]`, verified only against `examples/protein-ligand-basic/`,
whose complex happens to have exactly one HETATM residue -- the gap
was real but never exercised.

**One detection algorithm, shared by both entry points.**
`ligand_chemistry_restoration.py` gains:
- `detect_ligand_residue(complex_text) -> (resname, chain, residue_number)`
  -- groups `HETATM` records by `(resname, chain, residue number)`,
  excluding standard amino acids/metals/cofactors/water (the same
  exclusion sets `ComplexLigandParser` already uses for `compare`, not
  reinvented). Exactly one candidate: returns it, logs `Detected
  ligand residue: JZ4 (chain A, residue 167)`. Zero or more than one:
  raises `LigandDetectionError` (new, in this module) with an
  actionable message -- for "more than one", every candidate is
  listed, sorted, with a `--ligand-resname <RESNAME>` suggestion.
- `resolve_ligand_resname(complex_path, ligand_resname)` -- the single
  policy both callers use: an explicit resname always wins unchanged;
  `None` triggers detection.

**Deliberately NOT the same policy as `ComplexLigandParser`
(`compare`'s own ligand auto-detection).** That parser silently picks
the *largest* candidate group on a tie -- acceptable there, since a
wrong guess only costs a repeat RMSD comparison. Picking wrong here
would silently restore chemistry onto the wrong atoms, a correctness
failure, not an inconvenience -- so this refuses instead. Left
`ComplexLigandParser` unchanged; unifying it onto the same helper is
explicitly out of scope for this entry, noted as a real future option
(sharing the *algorithm*, not necessarily the *policy*).

**Known, explicitly accepted limitation:** does not disambiguate two
candidates sharing the same residue name in different chains (e.g. a
homodimer with `JZ4 A 167` and `JZ4 B 167`) -- `--ligand-resname`
selects by name only. Such a complex still raises the "multiple
candidates" error (both entries would list identically as `JZ4`),
rather than silently picking one or merging both. A future
chain/residue-precise selector would resolve this; not implemented
here, kept as a known gap rather than a silent guess.

**Real verification:** `_load_docked_mol` against a copy of the
shipped `examples/protein-ligand-basic/docked_complex.pdb` with an
extra synthetic `SO4` `HETATM` residue added -- correctly raises
`LigandDetectionError` naming both candidates
(`tests/unit/test_load_docked_mol.py::test_ambiguous_complex_without_charmm_gui_resname_raises`).
Existing real fixtures (`examples/protein-ligand-basic/`, `tests/
fixtures/cid3152/`) each have exactly one real HETATM residue, so
existing `_load_docked_mol`/`md run` tests are unaffected -- confirmed
by the full non-slow unit suite (1859 passed, up from 1852 pre-DD-104).
`prepare-complex` re-tested end-to-end against the user's own original
`3HTB.pdb` + `Conformer3D_COMPOUND_CID_12570.sdf` files with no
`--ligand-resname` flag at all: `INFO: Detected ligand residue: JZ4
(chain A, residue 167)`, succeeds.

**Explicitly out of scope:** `ComplexLigandParser`/`compare`'s own
detection policy (noted above, deliberately left as-is); a
chain/residue-precise selector for the same-resname-different-chain
case (noted above as a known limitation); DD-103B (untouched, same as
DD-104).

---

## DD-106 — [IMPLEMENTED] `--complex` input mode for `validate-docking`

**Status: implemented, real-tested.** A direct follow-up to DD-104/105,
motivated by a real gap found while executing VAL-003's own validation
(`docs/VALIDATION_CORPUS.md`): `dock2md validate-docking` required
`--crystal-ligand` to already be a chemically-complete, single-molecule
file. Starting from a real complex (a co-crystal structure, most
commonly) meant manually calling `restore_ligand_chemistry_from_complex`
by hand, outside the command entirely, before `validate-docking` could
even be invoked -- exactly the step this session had to do for VAL-003.

**One detection/restoration pipeline, three entry points now.**
`ValidationConfig` gains `complex`/`reference_ligand`/`ligand_resname`,
mutually exclusive with `crystal_ligand`/`dock_ligand` (validated in
`__post_init__`, same "pick one input shape" pattern DD-075 established
for `md run`'s `complex` vs. `receptor`+`ligand.docked_complex`). When
`complex` is given, `RedockingValidator._materialize_crystal_ligand_
from_complex` calls the SAME `resolve_ligand_resname`/
`restore_ligand_chemistry_from_complex` (DD-104/105, not `AtomMapper`)
already used by `prepare-complex` and `dock2md md run`, writes a real
chemically-complete SDF to a temp workspace, and sets it as BOTH
`crystal_ligand` and `dock_ligand` (matching this command's own
documented "usually identical" convention) -- every line of code past
that point is completely unchanged.

**Real end-to-end verification:** re-ran VAL-003's own redocking
validation using `--complex complex_chainA.pdb --reference-ligand
STI_ideal.sdf` instead of the manually-prepared `crystal_STI.sdf` --
succeeds with no manual step at all: `INFO: Detected ligand residue:
STI (chain A, residue 201)` -> `INFO: Derived crystal ligand from
complex...` -> **PASS (excellent)**, RMSD 0.36 A (consistent with the
0.38 A obtained the manual way, small difference from a different
random Vina seed). Also verified against `tests/fixtures/cid3152/
expected_complex.pdb` (real donepezil complex) and a synthetically-
ambiguated copy (extra `SO4` residue), correctly raising
`LigandDetectionError` naming both candidates. 6 new/updated unit
tests, full non-slow unit suite: 1865 passed (up from 1859).

**Explicitly out of scope:** no `--dock-ligand` override for the
`--complex` form yet (cross-docking a different ligand into an existing
complex's site) -- both derived ligands are always the same file, per
the command's own stated redocking convention; extending this is a
future, separate decision if cross-docking-from-complex is ever
requested. DD-103B untouched, same as DD-104/105.

---

## DD-107 — [IMPLEMENTED] Unify ligand-residue auto-detection across `prepare-complex`/`md run`/`validate-docking` and `--autobox-receptor`

**Status: implemented, real-tested.** Opened as an investigation while
a real GROMACS MD run (VAL-003) was executing concurrently
(`mdrun -nt 8`); implementation proceeded the same session after
confirming the actual work (editing Python + running the existing
fast unit suite, ~57s, on a 14-core machine with `mdrun` using 8) would
not meaningfully compete with it -- confirmed directly: `mdrun`'s
progress rate was unchanged before and after running the full non-slow
suite (twice) during this entry's implementation.

**Origin:** raised while confirming whether DD-105's `detect_ligand_
residue` could also help `dock`/`run`'s `--autobox-receptor` (the
"place a co-crystal complex, dock directly" workflow). It already
does -- `--autobox-receptor` is a real, shipped DD-054D capability,
not a gap. Investigating it surfaced the opposite finding: DD-054D's
own detector, `receptor_ligand_extraction.py::identify_receptor_bound_
ligand`, is markedly more rigorous than DD-105's `detect_ligand_
residue`, not the other way around.

**Direct comparison, grounded in both modules' real code:**

| | `detect_ligand_residue` (DD-105 — `prepare-complex`/`md run`/`validate-docking`) | `identify_receptor_bound_ligand` (DD-054D — `dock`/`run`'s `--autobox-receptor`) |
|---|---|---|
| Exclusion list | ~30 hand-picked residues (`STANDARD_RESIDUES`/`METALS`/`COFACTORS`/`WATER_RESIDUES` in `constants.py`) | PLIP's own curated `biolip_list` (465 real crystallization-artifact HETIDs) plus `METAL_IONS`/`UNSUPPORTED`, reused not duplicated |
| Covalent/coordinate attachment | Not checked -- a covalently-bound modified residue, glycan, or coordinated cofactor could be auto-selected as "the ligand" | Excludes any HETATM residue LINK/CONECT-bonded to a real protein `ATOM` record -- confirmed against real 1ATP/1HVR (modified residues), 1IGT/4EY7 (glycans), 4HHB (coordinated HEM) |
| Multi-`MODEL`/`altLoc` | Not checked | Rejected outright |
| Ambiguity handling | Refuses with a candidate list (DD-105) | Refuses with a candidate list, PLUS `audit_lines` naming every excluded candidate and why -- even on a clean success (found a real case, 6LU7, where a covalent ligand is correctly excluded but a second, unrelated, non-covalent small molecule is silently auto-selected instead; `audit_lines` makes that visible rather than hidden) |
| Validated against | Ad hoc test fixtures + VAL-003's real files | A dedicated 12-structure real-PDB survey (4EY7, 1ATP, 4HHB, 1CA2, 1IGT, 1BSG, 1D3Z, 193L, 1LDM, 3HTB, 6LU7, 1HVR) |
| Dependency | None beyond stdlib/constants | PLIP (already a hard dependency for interaction analysis elsewhere, but not currently required by `ligand_chemistry_restoration.py`'s callers) |

**Decision: `detect_ligand_residue` now delegates to
`identify_receptor_bound_ligand` directly, rather than maintaining a
second, less rigorous detector.** Answering this entry's own three
original sub-questions:

1. **Unified as one detector, one caller relationship** --
   `ligand_chemistry_restoration.py::detect_ligand_residue(complex_path:
   Path)` calls `identify_receptor_bound_ligand(complex_path)` and
   adapts its richer return (`ReceptorLigandCandidate` + `audit_lines`)
   down to the simpler `(resname, chain, resnum)` tuple DD-105's three
   callers already expect. `DockingRunnerError` (DD-054D's own
   exception type) is caught and re-raised as `LigandDetectionError`
   (DD-105's type), preserving one consistent exception type across
   `prepare-complex`/`md run`/`validate-docking`. `identify_receptor_
   bound_ligand`/`receptor_ligand_extraction.py`/`--autobox-receptor`
   are completely untouched -- this is additive reuse, not a rewrite of
   the more mature side.
2. **PLIP import-graph cost: real but pre-existing, not newly
   introduced by this change.** `receptor_ligand_extraction.py` already
   defers its `plip` import to inside `_biolip_exclusion_sets()`
   (called only when detection actually runs), so `import
   dock2md.ligand_chemistry_restoration` itself still doesn't require
   PLIP; a `prepare-complex`/`md run`/`validate-docking` invocation
   that actually needs auto-detection does now transitively need PLIP
   installed, which it didn't before. Accepted: PLIP is already a hard
   Dock2MD dependency (interaction analysis), so this doesn't add a new
   external dependency to the project, only extends where an existing
   one is exercised.
3. **Confirmed disagreement, not just theoretical:** while adapting
   this project's own existing tests to the new detector, a real
   disagreement surfaced immediately -- test fixtures using `SO4`
   (sulfate) as a second, deliberately-ambiguous HETATM candidate
   stopped being ambiguous at all under the new detector, because
   `SO4` is in PLIP's `biolip_list` and is now correctly excluded as a
   crystallization artifact. DD-105's old detector had no such
   awareness and would have treated `SO4` as a second legitimate
   ligand candidate, incorrectly raising "multiple candidates" for
   files that are not actually ambiguous. Test fixtures were fixed
   (using a non-`biolip_list` placeholder residue as the deliberate
   confounder instead), not the detector -- the new behavior is the
   correct one.

**Real end-to-end re-verification, both directions:**
`resolve_ligand_resname(Path("experiments/VAL-003_1IEP/complex_chainA
.pdb"), None)` still correctly resolves to `"STI"` (1IEP's real chain-A
ligand). `dock2md prepare-complex` re-run against the user's own
original `3HTB.pdb` + `Conformer3D_COMPOUND_CID_12570.sdf`: `INFO:
Detected ligand residue: JZ4 (chain A, residue 167)`, succeeds
unchanged. `--ligand-resname`/`charmm_gui_ligand_resname` (the CHARMM-
GUI ATOM-typed-ligand case, which `identify_receptor_bound_ligand`'s
HETATM-only scan would never find) is completely unaffected -- an
explicit resname still short-circuits detection entirely, exactly as
before. Full non-slow unit suite: 1865 passed (same count as before
this entry -- test content updated, not test count), run twice during
implementation with no observed effect on VAL-003's concurrently-
running `mdrun` progress rate.

**Explicitly out of scope:** `ComplexLigandParser`/`compare`'s own
detection policy (still separate, still silently-picks-largest,
appropriate for a diagnostic RMSD comparison -- noted in DD-105 as a
deliberate non-unification, unchanged here). DD-103B untouched, same
as every other DD in this series.

---

## DD-108 — [IMPLEMENTED] Unify `--engine generic`'s PDB-pose detection onto `identify_receptor_bound_ligand`

**Status: implemented, real-tested.** A direct follow-up to DD-107,
raised by the same question that motivated it: does DD-102's
`--engine generic` PDB-pose path (`generic_parser.py::_parse_pdb_pose`,
used by `dock2md build`/`batch`) have the same gap DD-105 had before
DD-107 fixed it? It did -- `_parse_pdb_pose` used `ComplexLigandParser`
(the `compare` command's own detector: silently picks the largest
HETATM group, no BioLiP/covalent-linkage/multi-MODEL awareness), the
same class of weaker detector DD-107 already replaced for
`prepare-complex`/`md run`/`validate-docking`. Unlike DD-105/106
(where the caller was new), `--engine generic`'s reconstruction path
is real, shipped, chemistry-committing production code -- exactly the
high-stakes category DD-107's rigor upgrade was meant for, not a
diagnostic tool like `compare` where a wrong guess just costs a
repeat run.

**Verified compatible before touching anything:** `identify_receptor_
bound_ligand` was directly tested against a bare ligand-only PDB (zero
protein `ATOM` records at all) -- one of the two input shapes
`--engine generic`'s PDB path must support (the other being a full
receptor+ligand complex) -- and handles it correctly, returning the
sole HETATM group with no special-casing needed.

**One piece was missing and had to be added, not just delegated:**
`identify_receptor_bound_ligand` returns only a `ReceptorLigandCandidate`
identity (chain/resname/resnum/icode) and coordinates internally
(`_RawResidue.coords`), not a full `Atom` list with names/elements/
serials `DockingPose` needs. New `receptor_ligand_extraction.py::
extract_candidate_atoms(path, candidate)` extracts exactly that
identity's real HETATM atoms -- critically, keyed on the SAME
`(chain, resname, resnum, icode)` `identify_receptor_bound_ligand`
already selected, never re-derived via a second, independent
selection rule (re-consulting `ComplexLigandParser` afterward would
have silently reintroduced the exact bug being fixed, if it would
have picked a different, larger-but-wrong residue).

**Real end-to-end verification:** `parse_generic_pose` re-run against
the user's own `3HTB.pdb` (JZ4, real deposited names) and
`experiments/VAL-003_1IEP/complex_chainA.pdb` (STI/imatinib, chain A)
-- both extract the identical atom sets as before this change. New
tests confirm the actual behavior change: a `SO4`-containing complex
(sulfate correctly excluded via PLIP's `biolip_list`, unlike the old
detector) and a genuinely ambiguous two-candidate complex (correctly
refuses now, where `ComplexLigandParser` would have silently picked
the larger one). Full non-slow unit suite: 1867 passed (up from 1865).

**Explicitly out of scope:** `ComplexLigandParser`/`compare` itself is
still untouched, per DD-107's own stated reasoning (a diagnostic
RMSD-comparison tool tolerates a wrong guess; a reconstruction command
that commits chemistry does not). DD-103B untouched, same as every
other DD in this series.

---

## DD-109 — [IMPLEMENTED] `--ligand-resname` override for `build`/`batch --engine generic`

**Status: implemented, real-tested.** A real regression found while
actually using DD-108's own upgrade during VAL-004 acquisition (1RA2,
*E. coli* DHFR + folic acid): `--engine generic`'s new, more rigorous
detector correctly excludes folic acid as a common crystallization/
cryoprotection artifact (PLIP's `biolip_list`) -- but folic acid is
ALSO VAL-004's actual, deliberate validation ligand in this structure.
Auto-detection therefore found zero candidates, and DD-108 had shipped
no override mechanism at all for `build`/`batch`'s PDB-pose path --
unlike `prepare-complex`/`validate-docking --complex`, which both got
an explicit `--ligand-resname` in DD-105/106. This is a real,
practically-encountered gap, not a hypothetical one -- found by
actually running the acquisition, not by inspection.

**Fix:** `--ligand-resname` added to `build`/`batch`, threaded through
`BuildConfig.generic_ligand_resname` -> `get_engine_adapter(...,
generic_ligand_resname=...)` -> `GenericPoseEngineAdapter.__init__` ->
`parse_generic_pose`/`_parse_pdb_pose`, passed straight through as
`identify_receptor_bound_ligand`'s own `explicit_id` -- the same
override mechanism `--autobox-receptor-ligand` already uses, not a
second, competing selector grammar. `get_engine_adapter` follows the
exact existing precedent `gnina_score` already established for a
single-engine-specific keyword.

**A real, worth-documenting asymmetry, not swept under the rug:**
`prepare-complex`/`validate-docking`'s `--ligand-resname` bypasses
detection ENTIRELY when given (any bare string is trusted directly),
so a bare resname always works there. `build`/`batch`'s new
`--ligand-resname` instead flows THROUGH `identify_receptor_bound_
ligand`'s own `explicit_id` (keeping its extra safety checks, e.g.
still refusing a covalently-linked residue even when explicitly
requested) -- which means a BARE resname only matches candidates that
already survived automatic exclusion. For a `biolip_list`-listed
target (the exact motivating case), a bare resname does NOT work
(confirmed: raises "does not match any automatically-detected ligand
candidate") -- the fully-qualified `CHAIN:RESNAME:RESNUM` form is
required to bypass the exclusion as a deliberate override (e.g.
`A:FOL:161`). Documented explicitly in the CLI help text rather than
left as a silent trap.

**Real re-verification:** `dock2md build --engine generic --ligand-resname
A:FOL:161` against the real VAL-004 1RA2 complex correctly extracts
all 32 FOL heavy atoms (downstream failure past that point is the
pre-existing, already-documented DD-103 `AtomMapper` name-collision
issue, unrelated to this fix). 3 new tests (bare-vs-qualified override
distinction, adapter-level threading). Full non-slow unit suite: 1869
passed (up from 1867).

---

## DD-110 — [IMPLEMENTED] `ligand.resname` override for `md run`'s general complex mode

**Status: implemented, real-tested.** The `md run` counterpart to
DD-109 -- same root cause, different command. Found the same way:
actually running VAL-004 acquisition (1RA2, folic acid) hit `md run`'s
complex mode too, since `_load_docked_mol` also calls `resolve_ligand_
resname` (DD-107). `charmm_gui_ligand_resname` exists as an override,
but is documented and enforced as CHARMM-GUI-only (set only by
`normalize_charmm_gui_for_gromacs`, never by config loading) -- the
general, non-CHARMM-GUI complex-mode path had no override at all.

**Fix:** new `ligand.resname` YAML key (`_LIGAND_KEYS`), parsed into a
new, separate `MDWorkflowConfig.ligand_resname_override` field --
deliberately NOT reusing/widening `charmm_gui_ligand_resname`'s
existing, documented CHARMM-GUI-only contract. `_load_docked_mol`
prefers `charmm_gui_ligand_resname` when set (mutually exclusive with
this one by construction), otherwise falls back to `ligand_resname_
override`.

**Different override semantics than DD-109's, and this is fine, not
inconsistent:** `resolve_ligand_resname` (used here, and by
`prepare-complex`/`validate-docking`) bypasses detection ENTIRELY when
given an explicit value -- a bare resname (e.g. `FOL`) is sufficient,
no `CHAIN:RESNAME:RESNUM` qualification needed, unlike `build`/
`batch`'s DD-109 override (which flows through `identify_receptor_
bound_ligand`'s own `explicit_id`, requiring the qualified form for a
`biolip_list`-excluded target). Two different override mechanisms
already existed before this entry (DD-104/105/106 established one,
`identify_receptor_bound_ligand`'s own `explicit_id` is the other) --
DD-110 uses the SAME one `prepare-complex` already uses, consistent
with that family, not a third new grammar.

**Real re-verification:** VAL-004's real `md_basic.yaml` with
`ligand.resname: FOL` added -- `dock2md md run` proceeds correctly
past ligand loading into parameterization/MD (previously failed with
"No automatic ligand candidate found" before this fix). 3 new tests
(YAML parsing, default-`None` behavior, `_load_docked_mol` override
resolution). Full non-slow unit suite: 1872 passed (up from 1869).

## DD-111 — [IMPLEMENTED] Bound catalytic metal ions are silently dropped before MD, not just before interaction analysis

**Status: IMPLEMENTED, 2026-07-30 (project-owner requested implementation
after reviewing the investigation below, scoped to "if not a huge job").**
Found while
acquiring VAL-005 (1CIL, human carbonic anhydrase II + `ETS` sulfonamide
inhibitor, real catalytic Zn2+ coordinated by His94/His96/His119 +
the inhibitor's own sulfonamide nitrogen -- confirmed directly from
1CIL's real `LINK` records). This is a real, practically-encountered
gap discovered by attempting the actual validation run, not a
hypothetical.

**What the investigation found.** `md run`'s complex-mode receptor
derivation (`md_receptor_extraction.py`'s `derive_protein_only_
receptor`/`filter_out_ligand_lines`) strips **every** `HETATM`/
`CONECT` record unconditionally before handing the receptor to `gmx
pdb2gmx` -- not just the detected ligand residue, but also any bound
metal ion, water, or cofactor. This is DD-075's own documented,
deliberate contract ("the complex-splitter strips everything
non-protein"), not a bug -- it exists so `pdb2gmx` never sees a
residue type it doesn't understand. The same underlying philosophy is
already documented for PLIP interaction analysis (DD-059B: metal
ions/waters excluded by default, `--include-hetatm` opts back in for
detection only, not force-field parameterization). But for MD
specifically, there is currently **no opt-back-in path at all** --
a catalytic metal ion that is structurally load-bearing for the
binding site (here, directly coordinating both three His side chains
*and* the ligand itself) is simply absent from every stage of the
simulation: parameterization, solvation, equilibration, production.

**Why this matters for VAL-005's specific role.** VAL-005 exists to
validate metal-containing binding-site handling (`VALIDATION_STRATEGY.md`
§2.1, `VALIDATION_CORPUS.md` VAL-005 candidate-selection record). A
real MD run with the catalytic Zn2+ silently removed would not
exercise that role at all -- the "coordination triad" invariant this
corpus already committed to checking (His94/96/119 + inhibitor
nitrogen) cannot even be evaluated post-hoc if the metal was never in
the simulated system. Running the MD stage anyway and reporting it as
"VAL-005 validated" would misrepresent what was actually tested.

**Why this looked like a real design question, not a quick fix --
and what changed.** Correctly including a coordinated metal ion in a
classical MD force field is, in general, a real scientific choice
among established approaches -- e.g. a simple nonbonded
nonpolarizable ion model, a bonded model (explicit harmonic
bonds/angles to the coordinating atoms, needing literature-sourced
Zn-His3 force constants), or a cationic-dummy-atom model (the most
commonly published approach for zinc metalloenzymes specifically, but
a genuinely new topology-generation code path). What made this
tractable as a small, safe fix rather than a multi-week feature: GROMACS's
own bundled `amber14sb.ff` -- Dock2MD's own default protein force
field -- already ships first-class, zero-bond, nonbonded ion residue
entries for exactly this class of ion (`aminoacids.rtp`'s `[ ZN ]`,
`[ MG ]`, `[ CA ]`, `[ FE ]`, `[ FE2 ]`, `[ CU ]`, `[ CU1 ]`, `[ CO ]`,
`[ NI ]`, `[ NA ]`, `[ K ]`, `[ CD ]`, `[ HG ]`, each a single-atom
residue with its own charge/LJ parameters, registered in
`residuetypes.dat` as type `Ion`), matching Dock2MD's own pre-existing
`METALS` constant (`constants.py`) name-for-name. `gmx pdb2gmx` was
confirmed, empirically, to accept a real receptor+`ZN` HETATM line
directly with zero extra plumbing (`Total charge 2.000 e` from the ion
alone, no error) -- the missing piece was never force-field support,
it was that Dock2MD's own pipeline was throwing the ion away before
`pdb2gmx` ever got the chance to use it. This is the simplest
scientifically defensible metal model (a classical nonbonded point
charge -- the same first-cut approach widely published for
zinc-metalloenzyme MD, not a novel or unvetted choice) -- a bonded or
cationic-dummy-atom coordination model remain possible future
refinements if a real run shows the ion drifting out of its
coordination geometry, but are explicitly NOT implemented here.

**The fix.** `md_receptor_extraction.py`'s `filter_out_ligand_lines`
(shared by both `md run`'s complex-mode receptor derivation AND
`prepare-complex`) now keeps a `HETATM` line when its residue name is
in `METALS`, instead of stripping every `HETATM` unconditionally.
Waters and non-metal cofactors are still stripped exactly as before --
this widens the rule for metal ions only, and only when they are not
the detected ligand itself (`ligand_resname` still takes priority).
No new YAML key, no new CLI flag -- a bound catalytic metal ion is now
simply preserved by default, the same way a receptor's own backbone
always was. 2 new unit tests (`test_md_receptor_extraction.py`):
metal-ion retention alongside water-stripping on both the default and
`ligand_resname` (CHARMM-GUI) code paths. Full non-slow suite: 2012
passed (up from 2010).

**Real regression caught during first end-to-end attempt (fixed, not
a code bug):** the first real run against VAL-005's own acquired files
failed at `gmx pdb2gmx` with "residues in the chain HIS4--ZN262 do not
have a consistent type" -- not a flaw in the fix above, but because
the hand-written acquisition script that built `complex.pdb`/
`receptor.pdb` had dropped 1CIL's own real `TER` record (present in
the raw RCSB download, immediately after the last protein `ATOM`)
while filtering lines. `pdb2gmx` requires an explicit chain break
between the protein and a same-chain-ID ion residue; restoring the
real `TER` line (not adding an artificial one) fixed it immediately --
confirmed via a direct manual `gmx pdb2gmx` reproduction before wiring
the fix back into the acquisition files. No source code changes needed
for this part; it's a data-preparation detail specific to VAL-005's
own files, recorded here since it's a real, non-obvious gotcha for
this same code path.

**Real re-verification:** VAL-005's real `prepared_complex.pdb`
(regenerated after the fix) now includes the Zn2+ HETATM record
(36 HETATM total: 35 ETS + 1 ZN, versus 35 before). `dock2md md run
--nt 8` on the real `md_basic.yaml` proceeds past ligand loading,
parameterization, and system preparation (topology merge/solvation/
neutralization all succeed with the ion present) into the MD stage
(em/nvt/npt/production) -- full results to be recorded in
`VALIDATION_CORPUS.md` VAL-005 §4 once the run completes.

**Follow-up (same day, project-owner-requested transparency
improvements):** the project owner reviewed the fix above and
pointed out it was a *silent* preserve/drop decision -- a user with an
unsupported metal ion (or a genuinely isolated, crystallization-
artifact one) would have no way to know without reading source code.
Two additions, both purely informational (no change to what is kept
or stripped):

1. `scan_metal_ions(lines)` -- a new, real, informational-only scan
   (never mutates/filters) that groups every `HETATM` line by (chain,
   resname, resnum) and reports two lists: `preserved` (single-atom
   residues Dock2MD keeps -- each entry also carries `nearby_residues`,
   real protein residues within 3.0 A of the ion, a purely
   informational putative-coordination-partner list, and `isolated`,
   True when nothing protein-side falls within 5.0 A, flagged as a
   possible crystallization artifact worth a user's attention) and
   `unsupported` (single-atom residues whose PDB element field names a
   real metal NOT in `METALS` -- e.g. Mo, W, a lanthanide -- reported,
   never silently dropped without comment).
2. `filter_out_ligand_lines` now calls this scan and reports every
   finding via `logger.info`/`logger.warning` before filtering --
   surfaces automatically through both `md run` and `prepare-complex`'s
   existing CLI logging (same mechanism that already prints "INFO:
   Detected ligand residue: ..."), with zero new CLI flags or YAML
   keys. Example output for a real coordinated ion: "Preserving metal
   ion ZN A:262 (force-field-supported) -- putative coordinating
   residues: HIS94, HIS96, HIS119." An isolated or unsupported ion
   instead prints a `WARNING`.

4 new unit tests (`scan_metal_ions`'s coordinated/isolated/unsupported/
multi-atom-guard cases). Full suite: 2016 passed (up from 2012).

**Explicitly deferred, not implemented here (project-owner's own
triage, in priority order for a future DD entry -- next number TBD at
implementation time, DD-112 was independently claimed by unrelated
concurrent work; check `DESIGN_DECISIONS.md`'s own current highest
number rather than assuming):**
- Force-field-specific ion support validation (currently `METALS`
  is a fixed list matching `amber14sb.ff` specifically; a different
  protein force field's own residue database is not consulted).
- A `RunManifest`/`MDStageDetail` structured record of which metals
  were preserved (currently log-line-only; real, but not yet
  machine-readable provenance).
- A post-MD trajectory-based geometry check (real Zn-His/Zn-ligand
  distances over the production trajectory, confirming the
  nonbonded ion model didn't let the coordination sphere drift) --
  the single most valuable next step for validating whether the
  chosen model is actually adequate, but a real trajectory-analysis
  feature in its own right (DD-100's class of work), not a quick
  addition to this entry.
- Bonded/cationic-dummy-atom coordination models, per-metal model
  selection (`ZN: bonded`, `FE: nonbonded`, etc.), and QM/MM export --
  all explicitly out of scope, per-metal-model configuration
  especially so ("I would not implement this yet" -- project owner).

Related: `DESIGN_DECISIONS.md` DD-059B (same underlying HETATM-
exclusion philosophy, PLIP side), DD-075 (the stripping contract this
entry widens on the MD side), `VALIDATION_CORPUS.md` VAL-005.

## DD-112 — [IMPLEMENTED] `validate-docking` crystal-vs-poses chain separation + `--figure` overlay PNG

**Status: IMPLEMENTED, 2026-07-30.** Found while inspecting VAL-005's
real `complex_all_poses.pdb` in Discovery Studio Visualizer (not a
hypothetical): the receptor loaded fine, but the "Ligand Groups" panel
listed all ten HETATM groups (the crystal `REF` ligand plus all nine
`P01`-`P09` docked poses) as ten visually indistinguishable rows,
because DS's tree labels each group by **chain** first and only
reveals the residue name on hover/expand. `write_multi_pose_complex`
put every ligand -- crystal and every docked pose alike -- on the same
single chain ID (`resolve_ligand_chain_id` called once, reused for
all), so residue name (`REF` vs `P0N`) was the ONLY thing
distinguishing them, and several common viewers simply don't surface
that in their default tree view. A user cannot tell which of the ten
rows is the real crystal pose without clicking through each one.

**Fix (bug, not a new feature): distinct ligand chains.**
`write_multi_pose_complex` (`redocking_validation.py`) now calls
`resolve_ligand_chain_id` TWICE -- once for the reference ligand,
once for the poses, the second call passing the first call's result
as an additional occupied ID so the two are guaranteed distinct and
still collision-free against the receptor's own chains. `REF` lands on
its own chain; every `P0N` pose shares a second, different chain. Any
viewer that groups by chain (DS Visualizer, and arguably a more
intuitive read in PyMOL/ChimeraX/VMD too) now shows the crystal pose
as visually separate at a glance, no expand/hover needed. Residue
naming (`REF`/`P01`...`P09`) is unchanged -- this is additive, not a
replacement identifier scheme. One new unit test
(`test_multi_pose_complex_uses_distinct_chain_for_reference`) asserts
the two ligand groups' chain sets are disjoint singletons.

**New feature: `--figure` overlay PNG.** Also requested directly (the
same real DS Visualizer inspection surfaced the question "do we have a
superimposed cocrystal-vs-top-pose figure output?" -- no, there wasn't
one). New `docking_figure.py` module, `render_pose_overlay_figure()`:
builds a small receptor + `REF` + top-scored-pose-only PDB (reusing
the same two-`resolve_ligand_chain_id`-calls pattern above) and
renders it via PyMOL (the `pymol-open-source` PyPI wheel) -- crystal
ligand as yellow sticks, top-scored docked pose as cyan sticks,
receptor pocket residues (within 4.5 Å of either ligand) as thin gray
lines for context, receptor cartoon (`dss`-assigned secondary
structure) as a light, transparent backdrop. Wired in as
`ValidationConfig.figure` / CLI `--figure`, writing
`docking_validation_overlay.png` alongside the existing four output
files.

**PyMOL is an optional dependency (Implementation Replacement
Principle: reuse a real, maintained renderer, never hand-roll 3D
molecular graphics).** Declared as the new `dock2md[figure]` extra
(`pymol-open-source` -- a real, independently PyPI-packaged
open-source wheel, not the same distribution as commercial Schrodinger
PyMOL, and unlike `openbabel` it registers normal pip-visible
metadata, so no conda-vs-PyPI shadowing risk). `--figure` is
opt-in/off-by-default specifically because this is a ~30 MB compiled
dependency that only the one PNG-rendering feature needs -- every
other `validate-docking` output (`docking_results.sdf`,
`complex_all_poses.pdb`, both RMSD reports) requires no PyMOL at all,
unaffected whether or not it's installed. Missing PyMOL is checked via
`ensure_pymol_available()` **before any docking runs**, not discovered
only after a real (potentially slow) redocking run has already
finished -- raises `DependencyMissingError` with a concrete
`pip install pymol-open-source` fix, the same pattern
`RDKitTopologyExtractor.validate_environment()` already established
for RDKit.

**Implementation note: `cmd.util.cnc` doesn't work against a `pymol2`
instance.** `render_pose_overlay_figure` uses `pymol2.PyMOL()`'s
instance-based API, not the classic `pymol.finish_launching()` global
singleton -- deliberately, so the function can be called more than
once in one process without touching global interpreter state.
`cmd.util.cnc()` (PyMOL's usual "color non-carbon atoms by element"
helper) turned out to default to the global `pymol.cmd` singleton
internally and raises `RuntimeError: Missing PyMOL instance` against
an instance-API `cmd` -- found by actually running the real render,
not by inspection. Replaced with the equivalent explicit per-element
`cmd.color(...)` calls (O/N/S/P/H) against the instance's own `cmd`.

**Real re-verification, not synthetic:** VAL-005's real
`val005_redocking/` output regenerated end-to-end with
`dock2md validate-docking --complex ... --figure --overwrite`, a real
Vina 1.2.7 binary, real receptor/ligand chemistry -- PASS (excellent),
top-scored pose RMSD 0.42 Å, `complex_all_poses.pdb` confirmed to carry
`REF` on chain `L` and all nine poses on chain `Z`, and a real,
non-empty `docking_validation_overlay.png` written and visually
inspected (crystal and top pose closely superimposed, consistent with
the 0.42 Å RMSD). 3 new unit tests (chain separation, `--figure`
produces a real PNG via a real PyMOL render, `--figure` without PyMOL
fails before the docking runner is ever reached) -- full non-slow unit
suite: 1880 passed (up from 1877), plus the one real-render test
(gated behind `pytest.importorskip("pymol2")`, ~95s, not part of the
"non-slow" count above since it does a real `ray=1` render).

Related: `DESIGN_DECISIONS.md` DD-097 (the `validate-docking` capability
this extends), DD-061B (`resolve_ligand_chain_id`'s own collision-free
chain-assignment contract, reused twice here rather than modified).

## DD-113 — [IMPLEMENTED] `validate-docking` fully-automatic and semi-automatic input modes

**Status: IMPLEMENTED, 2026-07-30 (project-owner request, with an explicit
scientific-correctness gate before implementation -- see below).**
DD-106 already let `validate-docking` accept `--complex` +
`--reference-ligand` instead of a pre-split `--crystal-ligand`, but
STILL required `--receptor` explicitly either way, and STILL required
`--reference-ligand` whenever `--complex` was used -- four real input
files, minimum, for the single most common real workflow: download one
crystal complex from the PDB, validate a docking protocol against it.
DD-113 adds two more-automatic modes on top, minimum to maximum:

1. **Automatic** -- `--complex` ALONE. Receptor extracted from the
   complex; ligand chemistry PERCEIVED FROM ITS OWN GEOMETRY (no
   template file at all).
2. **Semi-automatic** -- `--complex` + `--reference-ligand`. Receptor
   still auto-extracted; ligand chemistry from the template (DD-106's
   original mechanism, unchanged).
3. **Expert** -- `--receptor` + `--crystal-ligand` + `--dock-ligand`,
   no `--complex`. DD-097's original interface, byte-for-byte
   unaffected by this entry -- verified via the full pre-existing
   `TestRedockingValidatorEndToEnd` suite, none of which needed to
   change.

An explicit `--receptor`, in ANY mode, always wins over automatic
extraction -- checked first, unconditionally, in
`RedockingValidator.run`.

**The scientific-correctness gate, and why it passed.** The request
explicitly required verifying, BEFORE implementing complex-only mode,
that ligand chemistry could be reliably derived from a bare PDB ligand
with no template -- "driven by scientific correctness rather than
convenience alone," with permission to fall back to keeping
`--reference-ligand` mandatory if it couldn't. Investigation found this
mechanism ALREADY EXISTS in Dock2MD, just not wired into
`validate-docking`: `ligand_preparer.load_pdb_ligand_source`
(DD-102/DD-108's `--engine generic` PDB-pose backend) perceives bond
orders/aromaticity from real 3D geometry via Open Babel. Verified
directly against two independent real PDB entries, not assumed: `ETS`
extracted from a real 1CIL complex, and `JZ4` extracted from a real
3HTB complex, both compared by RDKit canonical SMILES against each
entry's own RCSB Chemical Component Dictionary "ideal" reference SDF --
EXACT matches both times, including `ETS`'s two stereocenters. This is
the same real-world precedent PyRx/AutoDockTools/Meeko-based manual
workflows already rely on for a bare PDB ligand (cited directly in
`load_pdb_ligand_source`'s own docstring) -- reusing it, not
inventing a new, uncharacterized mechanism. The one new function this
required, `ligand_chemistry_restoration.
restore_ligand_chemistry_from_complex_via_geometry`, is a thin
composition of `select_ligand_lines` (already existed) +
`load_pdb_ligand_source` (already existed) -- no new geometry-
perception code was written at all, per the Implementation Replacement
Principle.

**This is not a blanket claim of universal reliability, and is
documented as such everywhere it surfaces** (the new function's own
docstring, `--complex`'s and `--reference-ligand`'s CLI help text,
`docs/USAGE.md`). The two validated cases are representative,
drug-like, fully-organic ligands from two independent PDB structures --
evidence the mechanism works for the common case, not a universal
guarantee. Perception is bounded by input geometry and is NOT
guaranteed for: organometallic ligands, covalent inhibitors (a bond to
the protein itself, which this extraction never attempts to model), a
poor-resolution structure, a near-planar ring whose stereocenter's only
cue is a small out-of-plane displacement, or an ambiguous protonation/
tautomer state. `--reference-ligand` (mode 2) remains available and is
the recommended path whenever that level of assurance matters more
than not needing a second input file -- automatic mode is a
convenience default, not a replacement for it.

**Automatic receptor extraction reuses, rather than reimplements,
`md_receptor_extraction.derive_protein_only_receptor`** (new
`RedockingValidator._materialize_receptor_from_complex`) -- the exact
same DD-111 metal-ion-preservation logic `md run`'s complex mode
already uses, imported across module boundaries rather than forked.
This raised a real question worth resolving empirically rather than by
inspection: DD-111's metal-preservation contract was written for MD
(GROMACS's classical force fields support a monatomic ion as a
first-class nonbonded residue), and this project's own VAL-005
acquisition README had separately, manually excluded the same
complex's real catalytic Zn2+ from its DOCKING receptor, on the stated
assumption "Vina has no native metal-coordination scoring term."
Tested directly rather than assumed: running the real
`mk_prepare_receptor.py` against a receptor.pdb with the Zn2+ kept
(DD-111's own extraction output) succeeds cleanly and assigns the ion a
real AutoDock atom type (`Zn`, charge +2.000) in the resulting PDBQT --
Meeko does NOT error or silently drop it. The VAL-005 README's
assumption was about a real, still-true LIMITATION (no dedicated
metal-chelation SCORING bonus term in Vina's function), not an
inability to place the atom in the receptor at all -- and omitting a
structurally/electrostatically load-bearing ion from the pocket is
LESS physically realistic than keeping it as a plain nonbonded atom,
not the more conservative choice. Reusing DD-111's keep-by-default
policy for automatic docking-receptor extraction too was therefore the
scientifically correct call, not an oversight carried over from the MD
context it originated in.

**Follow-up verification (project-owner requested, post-review):**
confirming the ion is merely ASSIGNED an atom type is weaker evidence
than confirming it actually PARTICIPATES in docking -- checked with a
direct, controlled A/B comparison, not just inspection. Two receptor
PDBQTs prepared from the identical real 1CIL extraction, differing in
EXACTLY one HETATM (Zn2+ present vs. removed), docked against the
identical ligand/box/seed(42)/exhaustiveness(8) with a real Vina 1.2.7
binary (-7.130 kcal/mol top-scored affinity with Zn2+ present vs.
-7.297 without; top-pose atom coordinates differed too, confirmed by
diffing the first ligand atom's position between the two output
PDBQTs). Under these controlled conditions, retaining Zn2+ altered both
the reported affinity and the resulting pose relative to an otherwise
identical receptor lacking the ion, indicating that the docking engine
incorporates the preserved metal into the search/scoring process --
not merely inert bookkeeping in the receptor file that happens not to
error.

**The ligand-residue detection resolved once, shared by both
materializers.** `RedockingValidator.run` calls
`resolve_ligand_resname` (DD-107's `identify_receptor_bound_ligand`)
exactly once when `--complex` is given, passing the SAME resolved
residue into both `_materialize_receptor_from_complex` and
`_materialize_crystal_ligand_from_complex` -- avoids a duplicate
detection log line and a redundant real filesystem/PDB re-scan, and
guarantees both derivations agree on which residue is the ligand even
in an otherwise-ambiguous complex resolved only via `--ligand-resname`.

**CLI-level regression coverage, not just unit-level.** `--receptor`
dropped `required=True` (now optional at the argparse level, enforced
instead inside `ValidationConfig.__post_init__` as a `ValidationError`
-- NOT a `SystemExit`, a real, deliberate behavior change from bare
`validate-docking` previously failing at parse time). The pre-existing
`test_cli_validate_docking_command.py` test asserting the old
`SystemExit`-at-parse-time behavior was updated to match, not deleted
-- confirmed the new failure mode is still a real, actionable error
(`ValidationError`, caught and reported by `main()`'s existing
`Dock2MDError` handling), just raised one layer later than before.

**Real re-verification, end-to-end, via the actual CLI (not just
pytest):** all three modes run against VAL-005's real 1CIL complex,
via a real Vina 1.2.7 binary. Mode 1 (`--complex` only): PASS
(excellent), RMSD 0.93 Å, full log trace confirms ligand detection ->
receptor extraction (Zn2+ preserved, logged) -> geometry-perceived
ligand chemistry -> docking -> RMSD comparison, in that order. Mode 2
(`--complex` + `--reference-ligand`, receptor now ALSO auto-extracted,
a new combination): PASS (acceptable), RMSD 1.08 Å. Mode 3 (fully
explicit, exactly DD-097's original interface): mechanically unchanged
behavior confirmed (a deliberately mismatched idealized-coordinate
input correctly produces an honestly poor RMSD, per DD-097's own
long-documented "garbage crystal-ligand coordinates -> honest FAIL, not
silently rescued" contract). 8 new unit tests (automatic-mode
`ValidationConfig` construction, automatic/semi-automatic full
pipelines, explicit-receptor-overrides-automatic, metal-ion
preservation during automatic receptor extraction, geometry-perception
correctness against a known ligand) plus 3 CLI-parsing tests updated
for the new optionality -- full non-slow unit suite: 1889 passed (up
from 1880).

Related: `DESIGN_DECISIONS.md` DD-097 (the capability this extends),
DD-106 (the semi-automatic form's original mechanism, now one of
three modes rather than the only complex-based option), DD-102/DD-108
(`load_pdb_ligand_source`, the geometry-perception mechanism reused
here rather than reimplemented), DD-111 (the metal-ion-preservation
policy reused for docking-receptor extraction, newly confirmed
applicable outside its original MD context), DD-107
(`identify_receptor_bound_ligand`, resolved once and shared by both
new materializers).

## DD-114 — [IMPLEMENTED] `--default-altloc` passthrough for alternate-location receptors

**Status: IMPLEMENTED, 2026-07-30.** Found immediately after DD-113
shipped, by the project owner actually running `dock2md validate-docking
--complex 3HTB.pdb` -- 3HTB (T4 lysozyme L99A, one of the most common
docking benchmark structures) carries real alternate-location ('altLoc')
conformers on ten residues. `mk_prepare_receptor.py --read_pdb` refuses
to proceed at all when it finds one, with its own hard error naming
every affected residue and asking for `--wanted_altloc`/
`--default_altloc` -- and Dock2MD's shared `_meeko_prepare_receptor_
pdbqt` (`docking_runner.py`, used by every AutoDock-family runner:
Vina/Smina/GNINA) never passed either flag through. This is a
pre-existing gap independent of DD-113 -- it would have failed exactly
the same way for a hand-prepared `--receptor` under DD-097's original
expert-mode interface too. DD-113 didn't cause it; it just made it far
more likely to be hit immediately, since automatic mode is the first
time most users hand a real, unedited downloaded PDB straight to
receptor preparation rather than a receptor they (or PyRx/AutoDockTools)
had already hand-cleaned first.

**Fix:** `_meeko_prepare_receptor_pdbqt` gained an optional
`default_altloc` keyword, relayed verbatim to Meeko's own
`--default_altloc` when given. Threaded through `VinaRunner`/
`SminaRunner`/`GninaRunner`'s constructors (`self._default_altloc`,
consistent naming/pattern with the existing `cpu`/`seed` passthroughs)
and `validate-docking`'s new `--default-altloc` CLI flag -> `Validation
Config.default_altloc` -> `runner_kwargs`, gated the same way
`--exhaustiveness`/`--seed`/`--cpu` already are (vina/smina/gnina only,
rejected outright for autodock4/rdock rather than silently ignored).

**Deliberately NOT a silent default.** Dock2MD does not choose or guess
an altloc on the user's behalf -- which conformer is more physically
appropriate is a real scientific judgment call (occupancy, resolution,
biological context), not something to resolve automatically the way
`--complex`-only mode's other defaults (ligand auto-detection, metal
preservation) do. Omitting `--default-altloc` preserves the exact
existing behavior: Meeko's own actionable error, unchanged, naming
every affected residue. This keeps `--complex` alone honest about a
real limitation rather than papering over it -- consistent with every
other "fail loudly, never silently rescue a bad/ambiguous input"
decision already documented across this project (DD-097's crystal-
ligand-coordinate contract, DD-111's preserved/unsupported metal-ion
reporting).

**Scope, deliberately bounded:** only the rigid (non-flexible-residue)
receptor-preparation path was touched -- `validate-docking` never
exposes `flexible_residues` in the first place, so
`_meeko_prepare_flexible_receptor_pdbqt` (used by `dock`/`run`'s
flexible-docking mode) was left as a known, real, but out-of-scope gap
for this entry; likely a natural follow-up if a flexible-docking user
hits the same wall. `--default-altloc` was also added only to
`validate-docking`'s CLI, not `dock`/`build`/`run` -- the underlying
runner-level fix benefits any future CLI wiring identically, but
extending every command's argparse surface wasn't part of what
surfaced this bug.

**Real re-verification:** the project owner's own exact failing
command, `dock2md validate-docking --complex 3HTB.pdb`, still fails
with Meeko's original actionable error (unchanged, confirmed). Adding
`--default-altloc A` completes the full pipeline end-to-end against
the real, unedited 3HTB.pdb (FAIL/poor, RMSD 2.33 Å -- an honest
docking result for this box/exhaustiveness combination, not a defect).
2 new unit tests (`TestMeekoPrepareReceptorAltloc`, real Meeko
invocations against a synthetic altloc-bearing receptor derived from
the existing cid3152 fixture: fails without `--default-altloc`,
succeeds with it) plus 3 pre-existing flexible-receptor-prep tests
updated for `_meeko_prepare_receptor_pdbqt`'s new keyword-only
parameter -- full non-slow unit suite: 1891 passed (up from 1889).

Related: `DESIGN_DECISIONS.md` DD-113 (the mode that made this gap
much more likely to surface, not its root cause), DD-097 (the
`validate-docking` capability this CLI flag extends), DD-042
(`_meeko_prepare_receptor_pdbqt`'s original shared-across-runners
design, unchanged by this entry beyond the new optional parameter).

## DD-115 — [IMPLEMENTED] Two more real-complex robustness fixes, found via a proactive multi-file sweep

**Status: IMPLEMENTED, 2026-07-30.** After DD-114, the project owner
raised a real, valid concern: fixing failures one real file at a time,
reactively, doesn't build confidence that `--complex`-only mode (DD-113)
is actually ready for "every complex will have different
characteristics." Responded by running EVERY real complex file already
available locally through `dock2md validate-docking --complex` in one
sweep, BEFORE waiting for the next one to surface a problem by chance:
`3HTB.pdb` (DD-114, already fixed), `Minimized_4ey7.pdb`,
`md_standard_complex_4ey7.pdb`, `complex_original.pdb`,
`experiments/VAL-004_1RA2/complex.pdb`, `experiments/VAL-006_1HXW/
complex.pdb`. Two more real, distinct bugs surfaced -- both fixed here.
`complex_original.pdb`'s multi-`MODEL` rejection and `md_standard_
complex_4ey7.pdb`/`VAL-006`'s clean PASS runs are correct, EXISTING
behavior, not new findings.

**Fix 1: `config.receptor` never got DD-093's own element-column
normalization, only the docking-prep copy did.** Found against a real
`Minimized_4ey7.pdb` (Swiss-PdbViewer/Discovery Studio output, no
PDB element columns at all): docking itself completed successfully,
then `BuildEngine.reconstruct` (used AFTER docking, for RMSD/complex
output) failed its own `AtomValidator` with "Missing element" on
nearly every receptor atom. Root cause: the receptor is parsed TWICE,
independently -- once by the docking runner's own preparation
(`_meeko_prepare_receptor_pdbqt`, which already calls DD-093's
`ensure_pdb_has_elements` -- renamed here from `_ensure_pdb_has_
elements`, now a real second caller outside its original module -- on
its OWN internal copy), and separately by `BuildEngine.reconstruct`,
which reads `config.receptor` itself and never saw that normalized
copy. `RedockingValidator.run` now calls `ensure_pdb_has_elements` on
`config.receptor` itself, once, before either use -- closes the gap
for BOTH the docking-prep and the reconstruction re-parse, and applies
regardless of mode (an explicit `--receptor` missing element columns
under DD-097's original expert form would hit the exact same failure;
this was never `--complex`-specific, DD-113 just made it far more
likely to be hit on the very first run).

**Fix 2: `identify_receptor_bound_ligand`'s error messages assumed
their only caller was `--autobox-receptor`.** Found against a real
VAL-004 (`1RA2`, ligand `FOL`, BioLiP-excluded) `validate-docking
--complex` run: the zero-candidates error correctly explained WHY
detection failed, then told the user to fix it via
`docking.box.autobox_receptor_ligand` -- an option belonging to a
COMPLETELY DIFFERENT command (`dock`/`run`'s `--autobox-receptor`)
that `validate-docking` never even calls. The real fix for every
caller of `detect_ligand_residue` (`prepare-complex`, `md run`'s
complex mode, `validate-docking`'s `--complex` form) is
`--ligand-resname` (or the equivalent per-command override), and this
gap was NOT new to DD-113 -- `prepare-complex`/`md run` already shared
the same detector and would have printed the same wrong guidance for
any BioLiP-excluded ligand, just less likely to be hit than
`validate-docking`'s new one-command automatic path. Fix:
`identify_receptor_bound_ligand` gained an optional keyword-only
`override_hint` (default `None`, preserving the EXACT original
autobox-oriented sentence for `--autobox-receptor` and every other
pre-existing caller, verified via `TestOverrideHint`'s explicit
default-unchanged test); `detect_ligand_residue` now passes a
`--ligand-resname`-oriented sentence instead, for its three real
callers.

**A real, correctly-loud FAILURE was also found during the same sweep
-- deliberately NOT "fixed" away, because it isn't a bug.** With
`--ligand-resname FOL` supplied (fixing the Fix-2 message), automatic
chemistry perception (DD-113 mode 1) genuinely failed for `FOL`
("Explicit valence for atom # 0 N... greater than permitted") --
folic acid's charged carboxylates/protonation state is exactly the
kind of case DD-113's own documented reliability boundary already
named as NOT guaranteed. The system did precisely what it's supposed
to: failed loudly with `LigandDetectionError` and an actionable
`--reference-ligand` suggestion, rather than silently producing wrong
chemistry. Confirmed the escape hatch actually works: `--reference-
ligand experiments/VAL-004_1RA2/FOL_ideal.sdf` (mode 2) completes and
reproduces VAL-004's own already-documented real result (FAIL/poor,
RMSD 2.19 Å against the previously recorded 2.09-2.20 Å range) exactly.
This is the intended shape of "every complex is different": automatic
mode handles the common case, fails loudly and specifically (never
silently) on a real hard case, and mode 2/3 remain available as the
answer -- not a system that must handle 100% of inputs automatically
to be trustworthy.

**Real re-verification, the whole sweep, via the actual CLI:**
`Minimized_4ey7.pdb` -> PASS (acceptable), RMSD 1.34 Å (previously:
crashed at reconstruction). VAL-004/`FOL` zero-candidates error now
correctly says `--ligand-resname` (previously: wrong
`autobox_receptor_ligand` guidance); with the override plus
`--reference-ligand`, reproduces the documented real result exactly.
VAL-006/`RIT` -> PASS (acceptable), RMSD 1.92 Å, given enough wall
time (initial "failure" in the sweep was an impatient 90s test
timeout, not a real bug). 5 new unit tests (`TestOverrideHint`'s
default-preserved + custom-hint-replaces-both-message-branches;
zero-candidates hint correctness through the full
`RedockingValidator.run` path; a real element-column-missing complex
completing full automatic-mode reconstruction end-to-end) -- full
non-slow unit suite: 1896 passed (up from 1891).

Related: `DESIGN_DECISIONS.md` DD-113/DD-114 (what this sweep was
proactively re-verifying), DD-093 (`ensure_pdb_has_elements`'s
original normalization contract, reused/renamed-public here rather
than reimplemented), DD-107 (`identify_receptor_bound_ligand`, whose
error-message design this entry made caller-aware without changing
its detection logic at all).

## DD-116 — [IMPLEMENTED] Deduplicate repetitive per-pose log lines in `validate-docking`

**Status: IMPLEMENTED, 2026-07-30.** Found via direct real user feedback
against a real 6-pose `1NAX.pdb` run: "log of this command is huge, it
can irritate users." Root cause: `RedockingValidator.run`'s per-pose
reconstruction loop calls `build_engine.reconstruct(pose)` once for
EVERY returned pose, and that re-parses the SAME receptor file and the
SAME reference-ligand SDF fresh from disk each time -- `parser.py`'s
"Reading receptor.../Loaded receptor..."/"Reading ligand.../Loaded SDF
ligand..." and `chemistry.py`'s `AtomMapper` naming-ambiguity WARNING
are therefore byte-identical N times over (N = pose count) on every
real run, not an occasional edge case. A 9-pose run produced roughly
70 lines of output for what is, informationally, about a dozen
distinct events.

**Fix, deliberately scoped narrowly to `validate-docking`'s own loop,
not to `parser.py`/`chemistry.py` themselves.** New
`_DuplicateLogFilter` (a plain `logging.Filter`, keyed on `(logger
name, level, formatted message)`) is attached to
`logging.getLogger("dock2md.parser")` and
`logging.getLogger("dock2md.chemistry")` right before the per-pose
reconstruction loop, and removed again in a `finally` immediately
after -- an exact-duplicate message is suppressed; a message that
differs even slightly (e.g. `"Loaded pose 1 (25 atoms)"` vs. `"Loaded
pose 2 (25 atoms)"`) is NOT, since each of those genuinely confirms a
different pose was reconstructed. Deliberately NOT a global logging-
level change (e.g. demoting these to DEBUG in `parser.py` itself):
`build`/`batch`/`dock`/`run` call into the exact same logger lines
once per DIFFERENT ligand in a real screen, where an identical message
recurring would be either meaningful or genuinely rare -- changing
their verbosity globally, for a repetition problem that is specific to
validate-docking re-reconstructing the SAME ligand across multiple
poses, would have risked removing real per-ligand progress visibility
those commands' users may already rely on, for a benefit that doesn't
apply to them at all. The filter is attached/removed around ONLY this
one loop, in this one command's own code -- every other caller of
these logger lines is completely unaffected, verified directly (new
test asserts a fresh identical message pair logged after the loop
exits is NOT suppressed).

**What this is not:** not a change to the `--quiet` flag (already
existed, suppresses INFO entirely but not WARNING) and not a reduction
in genuinely distinct information -- every pose still gets its own
`"Loaded pose N"` confirmation and its own RMSD in the final table;
only the exact repeats of receptor/reference-ligand loading and the
(pose-invariant) atom-naming-ambiguity warning collapse to one
occurrence.

**Real re-verification:** `1NAX.pdb` (the exact real file the
complaint was raised against, 6 poses) -- the previously 6x-repeated
receptor/reference-ligand/ambiguity block now shows once, with
`"Loaded pose 1"` through `"Loaded pose 6"` still each shown once, in
order. 1 new unit test (`test_per_pose_reconstruction_logging_is_
deduplicated`, using the real 9-pose cid3152 fixture end-to-end,
asserting exactly one `"Loaded receptor"` message across all 9 poses,
AND that a fresh duplicate pair logged after the loop exits is NOT
suppressed) -- full non-slow unit suite: 1897 passed (up from 1896).

Related: `DESIGN_DECISIONS.md` DD-097 (the `validate-docking`
capability this improves), DD-113/DD-114/DD-115 (the same real-user-
testing-driven hardening cadence this entry continues).

## DD-117 — [IMPLEMENTED] CHARMM-GUI ligand directory is named after the real ligand resname, not a fixed "lig" folder

**Real bug, found via VAL-007's own acquisition attempt.** VAL-007
(`VALIDATION_CORPUS.md`) validates whether Dock2MD correctly ingests a
standard, unmodified, CURRENTLY-live CHARMM-GUI export -- not just the
one historical fixture (`charmm-gui-8471736604`) DD-090 was originally
built and tested against. A genuinely fresh CHARMM-GUI "PDB Reader &
Manipulator" + "Ligand Reader & Modeler" job (3HTB + JZ4, acquired
2026-07-30) failed `resolve_charmm_gui_project` outright: `"does not
match the one supported CHARMM-GUI layout -- missing ['lig/*.mol2',
'lig/*.sdf', 'lig/lig.prm', 'lig/lig.rtf']"`.

**Root cause.** `charmm_gui_project.py` hardcoded the ligand directory
name as `lig` and its topology/parameter files as literally
`lig.rtf`/`lig.prm`. This was never actually CHARMM-GUI's fixed
convention -- confirmed directly by comparing both jobs' real `RESI`
records: the fresh job's ligand is genuinely named residue `JZ4`, and
CHARMM-GUI names its own directory and files after that
(`jz4/jz4.rtf`, `jz4/jz4.prm`, `jz4/JZ4.sdf`). The one existing tested
fixture only ever worked because its own ligand happens to be
literally named residue `LIG` (its own `RESI LIG` record) -- a
coincidence of that one compound's naming, not evidence of a fixed
folder convention. The code's own existing `*.sdf`/`*.mol2` glob logic
already implicitly assumed resname-based naming for those two files;
the `.rtf`/`.prm` files and the directory name itself were the two
places this assumption was inconsistently NOT applied.

**The fix.** `_find_ligand_directory` (new) scans `directory`'s own
immediate subdirectories (excluding `toppar`) for one carrying any
real ligand-file signal -- its own `<name>.rtf`, `<name>.prm`, a
`*.sdf`, or a `*.mol2` -- and resolves `ligand_rtf`/`ligand_prm` as
`<found-dir>/<found-dir>.rtf`/`.prm`, dropping the hardcoded `"lig"`
name entirely. Deliberately does not require all four files to already
exist to identify the directory (only needs one ligand-file signal),
so a genuine partial omission (e.g. only `.prm` missing) is still
reported precisely by name, not degraded to "the whole ligand
directory is missing" the moment one file inside it happens to be
absent. Works for both the old fixture (`lig/lig.rtf`) and the new
resname-named one (`jz4/jz4.rtf`) without hardcoding either.

**Real re-verification:** both `charmm-gui-8471736604` (old fixture,
`ligand_resname == "LIG"`) and the fresh VAL-007 job (new fixture,
`ligand_resname == "JZ4"`) resolve correctly through the same code
path -- confirmed directly, not just via unit fixtures. 1 new real
regression test (`test_real_fresh_resname_named_ligand_directory_
resolves`, using the real fresh job, skipped if the untracked fixture
directory isn't present) plus updates to the existing missing-file
tests (their expected error-message format changed from a fixed `lig/`
literal to a discovered-or-generic-placeholder form). Full unit suite
for this module: 20 passed (up from 19).

Related: `VALIDATION_CORPUS.md` VAL-007 (the acquisition attempt that
found this), DD-090 (the original, incompletely-general assumption
this entry corrects).

## DD-118 — [IMPLEMENTED] Figure generation on by default, best-effort, top-scored + best-RMSD, publication resolution

**Status: IMPLEMENTED, 2026-07-30 (project-owner request, directly after
DD-112/DD-113 shipped `--figure`).** Real feedback on the shipped
`--figure` flag: it should not need an explicit flag at all for the
common case; it should produce TWO figures (the top-scored pose AND the
best-RMSD pose, collapsed to one if they're the same pose); resolution
should be publication-grade; and a missing PyMOL must never crash the
run, only skip the figure silently.

**Figure generation is now on by default (`ValidationConfig.figure:
bool = True`), with `--no-figure` to opt out.** `--figure` itself is
kept as an accepted, no-op flag (an existing invocation with `--figure`
must keep working, not become an "unrecognized argument" error) --
`--no-figure` is the real, new control. This is a genuine, deliberate
DEPARTURE from this project's usual "fail loudly, never silently
skip" philosophy (applied everywhere scientific correctness is at
stake -- chemistry, receptor/ligand identity, RMSD): a rendered figure
is a convenience output, not a result a user's actual scientific
conclusion depends on, so making it best-effort and silent-on-missing-
PyMOL is the right call specifically here, not a general relaxation of
that philosophy elsewhere.

**Missing PyMOL is now checked with a non-raising `is_pymol_available()`
(replacing the old `ensure_pymol_available()`, which raised
`DependencyMissingError`)**, checked once at the top of `run()`. If
`False`, one INFO log line explains why and every later figure step is
skipped -- confirmed empirically (`test_figure_silently_skipped_
without_pymol`, monkeypatching `is_pymol_available` to `False`): the
run completes normally, produces the full RMSD report with zero PNGs,
never an exception. `figure=False`/`--no-figure` skips the PyMOL check
entirely (verified by a test that fails loudly if `is_pymol_available`
is even called in that case) -- rather than probe-then-ignore, which
would cost the (small but nonzero) import-check time for nothing.

**Two figures, not one -- "first pose" (top-scored) vs. "best pose"
(lowest RMSD), exactly the report's own existing `top_scored_pose`/
`best_rmsd_pose` fields, not a new concept.** When they're the SAME
pose, only one figure is written, under the original filename
(`docking_validation_overlay.png`) -- no redundant duplicate. When they
differ, two clearly-named files are written instead
(`docking_validation_overlay_top_scored.png` /
`_best_rmsd.png`), each rendered and error-handled independently: a
render failure for one (a PyMOL crash against an unusual structure,
say) is logged and skipped without aborting the other or the rest of
the run. Real end-to-end verification against `1NAX.pdb` (`--complex`
only, no `--figure` needed): top-scored pose 1 (RMSD 2.20 Å) and
best-RMSD pose 2 (RMSD 1.04 Å) differed, so both files were written,
both real non-empty PNGs, both correctly labeled in the CLI's own
summary output.

**Resolution bumped from 1600x1200/300dpi to 3000x2250/300dpi** -- a
real 10x7.5 inch image at 300 dpi, the resolution most journals'
author guidelines require for a combined color+line figure, not merely
a screen-preview size. Real cost, disclosed rather than hidden: at
~3.5x the pixel count of the previous size, each individual ray-traced
render takes measurably longer (real timing during this entry's own
verification: full docking + two renders against 1NAX.pdb took several
minutes of wall time, most of it in the two high-resolution ray-traces,
not the docking itself) -- an accepted, deliberate tradeoff for
publication-grade output being the new default, with `--no-figure`
available whenever render time matters more than a ready-to-use figure.

**`docking_figure.py`'s `ensure_pymol_available` was renamed
`is_pymol_available` and its signature inverted (raise -> return bool)**;
`DependencyMissingError` is no longer imported by this module at all.
`render_pose_overlay_figure` itself is otherwise unchanged
except for the resolution constants -- it still assumes PyMOL is
importable (an `ImportError` there is a genuine caller-contract
violation, not something this function catches), matching the
project's usual "no defensive code for a precondition the caller
already guaranteed" convention.

**A DD-number collision, found and fixed before it caused real
confusion:** this work was originally drafted as "DD-117" (following
directly from DD-116), but a concurrent, unrelated session was
simultaneously working in the same repository and had already claimed
DD-117 for a real, different fix (CHARMM-GUI ligand-directory naming).
Caught by re-checking `docs/DESIGN_DECISIONS.md`'s own actual tail
before writing this entry (per this project's own standing rule: DD
numbers are assigned from the real ledger, never from memory or
assumption) -- renumbered to DD-118 throughout (code comments,
docstrings, tests) before this entry was written, avoiding two
different DD-117 entries existing simultaneously.

**Real re-verification:** 1899 non-slow unit tests pass (up from 1897
before this entry -- 2 new: silent-skip-without-pymol, and
no-figure-skips-the-check-entirely), plus the real two-figure render
test (`test_figure_is_on_by_default_and_writes_overlay_png`, gated
behind `pytest.importorskip("pymol2")`) and a real CLI run against
`1NAX.pdb` producing both files at the new resolution, visually
inspected.

**Same-day follow-up: real user report of a render "stuck for almost 5
minutes."** Investigated by direct timing, not assumption --
`cmd.png(..., ray=1)` on a real complex against a real 1NAX-scale
receptor legitimately took ~120s PER FIGURE (two figures = ~4 minutes),
and nothing was printed between "Comparing docked poses..." and the
final summary, so it looked identical to a hang even though it was
working the whole time. Root-caused with a checkpoint-timed re-run of
the exact render pipeline (found `cartoon_transparency=0.5` alone
accounted for ~80 of the ~120s -- confirmed by re-rendering with it
set to 0, which also confirmed transparency is NOT purely cosmetic:
an opaque cartoon visibly occludes ligand atoms in a tightly-packed
pocket, a real quality regression, not an acceptable trade for speed).
Instead of removing transparency, tuned the genuinely free wins,
measured directly: `antialias` 2->1 (~3x faster, confirmed side-by-side
image comparison shows no visible quality loss at this resolution) and
`ray_shadows` 1->0 (~30% faster, cast shadows carry no scientific
information in a binding-pocket figure). Combined real-world effect: a
full `validate-docking --complex 1NAX.pdb` run -- real docking, real
reconstruction, real Vina, AND both publication-resolution figures --
completed in 49.9s wall time (previously ~4-5 minutes for the figures
alone). Resolution and transparency themselves are UNCHANGED -- those
are the actual deliberate quality choices this entry already
established, not what was actually slow. Also added an INFO log line
immediately before each render ("Rendering top-scored-pose overlay
figure... this can take a minute or more at publication resolution"),
so even a genuinely slow render (a very large receptor, a loaded
machine) never again looks indistinguishable from a hang.

Related: `DESIGN_DECISIONS.md` DD-112 (the original `--figure`
capability this makes default-on and best-effort), DD-113/114/115/116
(the same real-user-testing-driven hardening cadence this entry
continues).

## DD-119 — [SUPERSEDED BY DD-123] CHARMM-GUI's own N-terminal patch atoms are not recognized by pdb2gmx's terminal-database auto-selection

**Status: SUPERSEDED, 2026-07-30 -- the root-cause hypothesis below was
WRONG.** Direct reproduction (`gmx pdb2gmx -ter`, run by hand against
this exact receptor) found the real cause is unrelated to CHARMM-GUI's
own N-terminal patching: it is a force-field-port terminus-name
collision (`ethers.n.tdb`'s `[ MET1 ]`) that affects ANY protein
starting with Met run through this force field, CHARMM-GUI or not. See
DD-123 for the real root cause, the fix, and the real end-to-end
verification (VAL-007's own receptor now completes preparation and a
full em/nvt/npt/production run). This entry is kept for its own
investigation history, not because its hypothesis held up.

**Original (incorrect) hypothesis, kept for the record.** Found while
attempting VAL-007's real, end-to-end MD run against a genuinely fresh
CHARMM-GUI export (3HTB+JZ4, `charmm-gui-8539542692`) -- the first time
DD-099's CHARMM-GUI+GROMACS normalization path has been driven all the
way through a real `mdrun`, not just config/path-resolution-level
testing (per [[project_dd099_charmm_gui_gromacs]]'s own note: "full
mdrun deferred to release validation"). DD-117 (this same investigation
session) already fixed the path-resolution-level bug that blocked
getting this far at all.

**What happened.** `gmx pdb2gmx` (charmm36-feb2026_cgenff-5.0.ff,
against `step1_pdbreader.pdb`'s own protein-only receptor, derived per
DD-075) fails immediately on the very first residue:

```
Fatal error:
atom C1 not found in buiding block 1MET while combining tdb and rtp
```

**Real, confirmed root cause candidate (not yet fixed).** CHARMM-GUI's
own PDB Reader output already applies ITS OWN N-terminal patch before
Dock2MD ever sees the file -- confirmed directly: residue 1 (MET) in
`step1_pdbreader.pdb` carries `HT1`/`HT2`/`HT3` (CHARMM's own
three-hydrogen ammonium/NTER patch naming), not the atom names a
standard, unpatched PDB N-terminus would have. `gmx pdb2gmx` run
without any terminus override auto-selects a default terminal patch
from its own `.n.tdb` database and tries to reconcile it against the
residue's actual atoms -- and fails, because the residue is already
patched and doesn't match what pdb2gmx expects to find/add. This is a
different problem in kind from DD-117: not a file-discovery bug, but a
real question of whether `PreparationEngine`'s existing `gmx pdb2gmx`
invocation (built for a plain, unpatched receptor -- DD-063's own
standard contract) is even the right way to convert an
ALREADY-CHARMM-GUI-PATCHED PDB into a GROMACS topology, versus needing
an explicit `-ter`/terminal-database selection, or reusing CHARMM-GUI's
own PSF-derived topology more directly instead of re-deriving one from
scratch via `pdb2gmx`.

**Why this is a real design question, not a quick fix.** Getting
protein terminal chemistry wrong in a production MD run is exactly the
kind of error that would NOT be obviously visible from "did mdrun
crash" -- a wrong terminal patch changes real physics (net charge,
capping-group presence) silently. This needs either: (a) confirming
which explicit `-ter`/`-vsite` GROMACS options correctly tell `pdb2gmx`
"do not apply any terminal patch, the input's own N-/C-terminal atoms
are already correct as given" (if GROMACS supports that for a
CHARMM-36-ported force field at all), or (b) building the GROMACS
topology from CHARMM-GUI's own PSF/CRD output (`step1_pdbreader.psf`/
`.crd`, already present in every CHARMM-GUI job, already correctly
patched) via a real PSF-to-GROMACS-topology conversion path instead of
re-deriving one via `pdb2gmx` at all -- a materially different, larger
architectural change than option (a). Neither should be guessed at
without confirming which is scientifically correct.

**What was NOT blocked by this.** DD-117's own fix (ligand-directory
resolution) is real, independently verified, and unaffected -- this is
a second, later, deeper problem in the same overall pipeline, only
reachable once DD-117's blocker was cleared. VAL-007 status: acquired,
DD-117 bug found+fixed, full end-to-end MD blocked pending this
investigation.

Related: [[project_dd099_charmm_gui_gromacs]] (the normalization path
this investigates), `VALIDATION_CORPUS.md` VAL-007, DD-117 (the
earlier, already-fixed blocker in the same acquisition attempt).

## DD-120 — [IMPLEMENTED] Duplicate "Suggested fix:" line when `detect_ligand_residue` wraps a `DockingRunnerError`

**Status: IMPLEMENTED, 2026-07-30.** Found via a real proactive sweep of
every complex file available locally (a direct follow-up to DD-115's
own sweep methodology, this time specifically re-checking after DD-118)
-- a missing/mistyped `--complex` file (a real, simple typo: `1D3H(1)
.pdb` vs. the actual `1D3H.pdb` on disk) printed:

```
ERROR: Dock2MD failed: Receptor not found: '1D3H(1).pdb'.
Suggested fix: Check the path is correct and the file exists.
Suggested fix: Check the path is correct and the file exists.
```

-- the same suggestion, twice. Root cause: `detect_ligand_residue`
(`ligand_chemistry_restoration.py`, shared by `prepare-complex`/`md
run`'s complex mode/`validate-docking`'s `--complex` form) caught the
underlying `DockingRunnerError` and re-raised it as
`LigandDetectionError(str(exc), fix_suggestion=exc.fix_suggestion)`.
`str(exc)` is NOT the raw message -- `Dock2MDError.__init__` already
appends `fix_suggestion` as a `"Suggested fix: ..."` line when building
the exception's own string representation, so passing `str(exc)`
(already-suggestion-appended) as the new exception's `message`, AND
ALSO passing `fix_suggestion=exc.fix_suggestion` again, caused
`LigandDetectionError`'s own `__init__` to append the SAME line a
second time. Fix: use `exc.message` (the raw text `Dock2MDError`
stores before appending anything) instead of `str(exc)`. This bug
predates DD-118/DD-115 -- the wrapping pattern was unchanged by either
of those entries, only surfaced now by re-sweeping real complex files
after other, unrelated fixes landed. Confirmed no other call site in
the codebase repeats this `str(exc)` + `fix_suggestion=exc.
fix_suggestion` anti-pattern (grepped directly, not assumed).

**Real re-verification:** the exact real failing command (`--complex`
pointed at a nonexistent file) now prints the suggestion once. Also
re-swept every other real complex file available locally as a general
regression check while investigating (`1D3H.pdb` with `--default-
altloc A`, `3HTB_md_ready.pdb`, `Final_receptor.pdb` -- correctly
rejected as ligand-free since it genuinely has no HETATM records at
all, `experiments/VAL-003_1IEP/complex_chainA.pdb` -- geometry
perception correctly fails loudly on imatinib/STI's valence, and
`--reference-ligand STI_ideal.sdf` correctly recovers PASS (excellent),
RMSD 0.35 Å, matching VAL-003's own previously recorded 0.38 Å): all
behaved correctly, no new regressions found. 1 new unit test
(`test_missing_complex_file_reports_suggested_fix_exactly_once`) --
full non-slow unit suite: 1900 passed (up from 1899).

Related: `DESIGN_DECISIONS.md` DD-115 (the `override_hint` mechanism
this same function call already carries, unaffected by this fix),
DD-107 (`detect_ligand_residue`'s original delegation to
`identify_receptor_bound_ligand`, whose exception this wraps).

## DD-121 — [IMPLEMENTED] Auto-default `--default-altloc` instead of hard-failing, when occupancy is tied

**Addendum 2026-11-07 (issue #518, bug fix to the behaviour above, no policy change).** The detector counted a residue as altloc only when it carried two or more codes. `validate-docking --complex` extracts a receptor that keeps one conformer's atoms but leaves their altLoc letter (DD-436), and Meeko refuses any residue that carries a letter, so on 4 of 10 redockable corpus systems (VAL-002, 010, 012, 015) the documented auto-default did not apply and the run stopped. `_detect_altloc_conformers(..., include_single=True)`, used only by `_choose_default_altloc` (receptor preparation), now also reports single-code residues, and their code, when NO residue has two or more codes; the default call is unchanged, so the Validation G harness (`choose_receptor_default_altloc`, DD-244) behaves as before, and receptors that already have multi-code residues are unchanged, so no run that succeeded before changes. The choice stays the deterministic tie-break and is recorded as in DD-463. Checked: the default path of VAL-002, VAL-010 and VAL-015, refused before, now `PASS (excellent)` at 0.33, 0.34 and 0.38 A (seed 101) with the auto-default warning; 43 tests in `test_docking_runner.py` and the new `test_issue518_single_altloc_detector.py` pass. VAL-012 was not run (it refuses later, at pose reconstruction). Not run: the slow tier.

**Status: IMPLEMENTED, 2026-07-30 (project-owner request, explicit
confirmation given before implementing since this reverses part of
DD-114's own stated reasoning).** Real friction, reported three times
in the same session against the same real file (`1D3H.pdb`, a
filename-typo confusion aside): DD-114 made an altloc-bearing receptor
work at all (previously an unconditional failure), but still required
`--default-altloc` on every single invocation, with no way to make
`--complex`-only automatic mode (DD-113) genuinely "just work" for a
real, common structural feature.

**The empirical check that justified reversing DD-114's "never guess"
stance here, specifically.** Before changing anything, checked real
occupancy data (PDB column 55-60) for every altloc-bearing residue in
two real structures already in this project's own test corpus (3HTB,
1D3H) -- not assumed. Every single conformer pair in both structures is
recorded at EXACTLY tied 50/50 occupancy. This matters: DD-114's
original reasoning ("which conformer is more physically appropriate is
a real scientific judgment call, not something to silently resolve")
is still correct in general, but when occupancy is genuinely tied,
there IS no more-physically-appropriate choice to silently resolve --
picking `'A'` (the conventional first-listed conformer) is a
deterministic tie-break, not a guess dressed up as one. DD-114's
underlying concern (Dock2MD shouldn't invent a scientific answer that
doesn't exist) is honored, not violated, by this change.

**Fix:** new `docking_runner._detect_altloc_conformers(receptor_path)`
-- a pure PDB-column scan (mirrors `ensure_pdb_has_elements`'s own
existing pattern), returning every residue with more than one distinct
altLoc code and the full set of codes seen. `_meeko_prepare_receptor_
pdbqt`, when `default_altloc` is `None`, now calls this BEFORE
invoking Meeko: if altloc residues are found, `default_altloc` is set
to `'A'` (or the first available code if `'A'` itself isn't one of
them), and a real `logger.warning` names every affected residue and
the code chosen -- never silent, and `--default-altloc`/an explicit
`default_altloc=` kwarg still overrides this entirely when given (no
detection or auto-defaulting even attempted in that case).

**Real re-verification:** the project owner's own exact command,
`dock2md validate-docking --complex 1D3H.pdb` (zero extra flags),
which previously failed with Meeko's hard altloc error, now completes
end-to-end: PASS (acceptable), RMSD 1.70 Å -- byte-identical result to
the same run with `--default-altloc A` passed explicitly, confirmed
directly. The WARNING line was confirmed present and correctly naming
all 5 affected residues (`A:SER155, A:SER188, A:SER313, A:GLN315,
A:SER337`). 2 tests updated in `TestMeekoPrepareReceptorAltloc`
(the old "fails without default_altloc" test necessarily replaced,
since that's exactly the behavior this entry intentionally changes;
new tests assert the auto-default warning fires with the right
residue/code, and that an explicit `default_altloc` suppresses it
entirely) -- full non-slow unit suite: 1900 passed (unchanged count,
1-for-1 test replacement).

Related: `DESIGN_DECISIONS.md` DD-114 (the original passthrough
mechanism this builds on, not replaces -- explicit overrides still
work identically), DD-113 (the automatic-mode promise this closes a
real remaining gap in), DD-093 (`ensure_pdb_has_elements`, the
existing scan-then-normalize pattern `_detect_altloc_conformers`
mirrors).

## DD-122 — [IMPLEMENTED] Complete the "auto-detect, explicit override always wins" ligand-resname policy across every entry point that still lacked it

**Status: IMPLEMENTED, 2026-07-30 (project-owner request, made while
reviewing DD-117's CHARMM-GUI ligand-directory fix).** DD-107 unified
ligand-residue auto-detection across `prepare-complex`/`md run`/
`validate-docking`/`--autobox-receptor`; DD-109/DD-110 gave that
detector an explicit override at every one of those entry points
(`--ligand-resname`, `ligand.resname`). Two real gaps in that coverage
were found by re-auditing every place a ligand resname still has to be
found, rather than assuming DD-107/109/110 already reached everywhere:

1. **CHARMM-GUI's own ligand-directory discovery.** DD-117 replaced a
   hardcoded `lig/` folder name with `_find_ligand_directory`'s
   content-sniffing scan (any subdirectory carrying a `.rtf`/`.prm`/
   `.sdf`/`.mol2` signal) -- real auto-detection, but with no override
   at all: an ambiguous real job (more than one candidate directory) or
   a future CHARMM-GUI naming convention that scan doesn't recognize had
   no escape hatch. Fixed: new `charmm_gui.ligand_resname` YAML key
   (`_CHARMM_GUI_KEYS`, `md_workflow_config.py`) and a matching
   `ligand_resname` parameter on `resolve_charmm_gui_project`
   (`charmm_gui_project.py`) -- when given, `_resolve_ligand_directory_by_
   resname` locates the directory by name directly (CHARMM-GUI's own
   convention: the resname lowercased, e.g. `jz4/` for resname `JZ4`,
   confirmed against both this project's real CHARMM-GUI fixtures),
   bypassing the content-sniffing scan entirely. This is a different
   problem from DD-107's detector (locating a directory on disk vs.
   picking a residue out of an assembled complex PDB), so it is a
   parallel override, not a literal call into `resolve_ligand_resname`
   -- but it follows the identical "auto-detect by default, explicit
   override always wins" precedence, not a third, differently-shaped
   policy.
2. **Quick MD CLI's `--complex`/`--ligand` input mode
   (`md_quick_config.py`) had no override at all.** Every other entry
   point that auto-detects a ligand residue out of a complex PDB
   (`prepare-complex`, `md run`'s YAML complex mode, `validate-docking
   --complex`) already had `--ligand-resname`/`ligand.resname`; Quick MD
   CLI's own `--complex ... --ligand ...` form (GAFF2/OpenFF/CGenFF, any
   engine) was a real, previously-unnoticed exception -- if DD-107's
   auto-detection was ambiguous or wrongly excluded the real ligand (the
   same real VAL-004/folic-acid class of case DD-110 was written for),
   there was no way to fix it short of switching to a full YAML config.
   Fixed: new `--ligand-resname` CLI flag, threaded through
   `QuickMDInputs.ligand_resname` -> `MDWorkflowConfig.
   ligand_resname_override` -- the exact same field `ligand.resname`
   populates in YAML mode, so both paths converge on one policy, not two.

**Explicitly not changed:** `_find_ligand_directory`'s and
`identify_receptor_bound_ligand`'s own auto-detection algorithms --
both keep working exactly as before when no override is given. This
entry only closes override-coverage gaps, it does not touch detection
logic.

Tests: `test_charmm_gui_project.py` (+4: override bypasses
content-sniffing, wins over an ambiguous multi-candidate scan, reports
the same structured missing-files error when the override matches
nothing), `test_md_workflow_config.py` (+1: `charmm_gui.ligand_resname`
end to end), `test_md_quick_config.py` (+2: defaults to `None`
unchanged, `--ligand-resname` passes through as the override).

Related: DD-107 (the detector this parallels but does not call), DD-109
(`--ligand-resname` for `build`/`batch --engine generic`), DD-110
(`ligand.resname` for `md run`'s YAML complex mode -- the field Quick MD
CLI's new flag also populates), DD-117 (the CHARMM-GUI directory
auto-detection this adds an override on top of).

## DD-123 — [IMPLEMENTED] `pdb2gmx`'s automatic terminus selection silently picks a colliding, non-protein terminal patch for CHARMM/CGenFF-port force fields

**Status: IMPLEMENTED, 2026-07-30 (project-owner request: "don't skip
blockers, take it as a chance" -- DD-119 was reopened and investigated
for real rather than left as a filed-and-abandoned open question).**
DD-119 originally hypothesized that VAL-007's `gmx pdb2gmx` failure
(`atom C1 not found in buiding block 1MET while combining tdb and rtp`)
was caused by CHARMM-GUI's own already-applied N-terminal patch
conflicting with `pdb2gmx`. Direct reproduction proved that hypothesis
WRONG.

**Real root cause, found by direct reproduction (`gmx pdb2gmx -ter`,
run by hand against VAL-007's own receptor, `step1_pdbreader.pdb`).**
`pdb2gmx`'s own automatic (non-`-ter`) terminus selection matches a
terminus-database entry's NAME exactly against the residue name (e.g.
"MET" + digit "1"/"2" for the start/end terminus respectively) --
regardless of which `.n.tdb`/`.c.tdb` FILE in the force-field directory
actually defines that entry. The real `charmm36-feb2026_cgenff-5.0.ff`
port (used by both the "CGenFF" and "CHARMM" families) bundles CGenFF's
own small-molecule terminal patches alongside the protein ones:
`ethers.n.tdb`'s `[ MET1 ]` / `ethers.c.tdb`'s `[ MET2 ]` -- literally
"Append terminal methyl group adjacent to CH2", a small-molecule ether
cap with nothing to do with the amino acid -- happen to collide with
residue name "MET" and silently win over the correct, standard protein
terminus (confirmed directly: `pdb2gmx -ter`'s own interactive menu
lists `0: MET1` FIRST, the exact one auto-selection silently picks,
with the correct `1: NH3+` sitting right below it, unused). This
affects ANY protein starting with Met -- the near-universal
translation-initiator residue -- through this force-field port,
CHARMM-GUI or not; it was only ever encountered via the CHARMM-GUI path
because that is the first time this project drove a real CHARMM/CGenFF
receptor through `pdb2gmx` past the ligand-directory-discovery stage
(DD-117) at all. GROMACS-bundled `amber14sb.ff` (GAFF2/OpenFF) was
checked directly and has no such collision -- this is scoped to the
CHARMM/CGenFF-port families only, not a general `pdb2gmx` risk.

**Fix (`preparation_engine.py`):** `_prepare_receptor` now takes
`force_field_family`; when it is `"CGenFF"` or `"CHARMM"`
(`_CHARMM_PORT_FF_FAMILIES`), it never trusts automatic selection.
`_select_charmm_termini` runs a throwaway PROBE `pdb2gmx -ter`
invocation first (placeholder `"0\n"` answers, its own topology output
discarded -- only the menu TEXT is read), `_parse_terminus_menus`
extracts every "Select start/end terminus type for X" block printed,
and `_choose_terminus_index` picks from a curated, chemistry-reviewed
priority list per terminus kind -- residue-specific overrides genuinely
required by CHARMM36 (`GLY-NH3+`, and `PRO-NH2+` for proline's ring
nitrogen, which cannot take a third hydrogen the way a plain primary
amine can) are preferred FIRST, falling back to the plain, standard
`NH3+`/`COO-`. If none of the priority names are offered for a given
terminus, a structured `PreparationError` is raised naming every option
that WAS offered -- never a silent guess. The real, second invocation
then runs with `-ter` and the chosen indices piped via stdin, in the
same order the probe already confirmed the menus appear in.

**Real end-to-end verification.** `dock2md md run` against VAL-007's
own real CHARMM-GUI/GROMACS config (`experiments/
VAL-007_3HTB_charmm_gui/md_charmm_gui.yaml`, a short smoke-test
production length for verification speed only) now completes
preparation and a full em/nvt/npt/production run, with the fix's own
log lines confirming the correct choice was made:
```
INFO: Terminus auto-selection for MET-1: chose 'NH3+' (this force
field's own standard patch, not necessarily pdb2gmx's own default
choice -- see DD-123).
INFO: Terminus auto-selection for ASN-163: chose 'COO-' (this force
field's own standard patch, not necessarily pdb2gmx's own default
choice -- see DD-123).
```
The only remaining failure at that point was `PCAAnalyzer` refusing a
single-frame trajectory (`ValueError: No covariance information can be
gathered from a single trajectory frame`) -- an artifact of the
deliberately short smoke-test production length used for fast
verification, not a real bug.

**Confirmed with the full, real corpus-standard run, 2026-07-31.** The
same config at its real 1.0 ns production length completed em/nvt/npt/
production and full trajectory analysis (including `PCAAnalyzer`) with
no error, producing physically sensible results: protein backbone RMSD
stabilized (mean 0.092 nm, second-half std 0.012 nm), the ligand stayed
in the L99A/M102Q cavity (COM displacement mean 0.070 nm), and
interaction-occupancy analysis reproduced the cavity's own known
hydrophobic lining (Phe153/Ala99/Leu121/Leu118/Leu84/Phe114/Val87) plus
stable hydrogen bonds (Ile27 100%, Asp70 99%, Gln102 98%) -- see
`docs/VALIDATION_CORPUS.md` VAL-007 §4 for the full writeup. VAL-007 is
now VALIDATED, not merely unblocked.

**Explicitly not changed:** GAFF2/OpenFF's `_prepare_receptor` call
path (amber14sb.ff, no collision, single-pass invocation unchanged);
option (b) from DD-119's original writeup (building the GROMACS
topology from CHARMM-GUI's own PSF/CRD instead of `pdb2gmx`) is no
longer needed now that the real cause is understood and fixed at the
`pdb2gmx` invocation level.

Tests: new `test_preparation_engine_termini.py` (+7: parses a real,
verbatim captured menu excerpt; picks `NH3+` over the colliding index-0
`MET1`; picks `COO-` for the C-terminus; prefers `GLY-NH3+`/`PRO-NH2+`
when offered; raises a structured error when no standard patch is
offered). Full unit suite: 1907 passed, 2 skipped (unchanged count +7
new). Full real integration suite (`test_md_cli_contract.py`, real
`gmx mdrun`): 15 passed, unaffected (none of those fixtures use the
CHARMM/CGenFF-port families).

Related: DD-119 (the original, now-superseded investigation), DD-099
(the CHARMM-GUI+GROMACS normalization path this receptor topology
generation step is part of), DD-117 (the earlier blocker in the same
VAL-007 acquisition), `VALIDATION_CORPUS.md` VAL-007.

## DD-124 — [IMPLEMENTED] OpenMM trajectory analysis, previously entirely skipped

**Status: IMPLEMENTED, 2026-07-31 (project-owner request: "beyond what we're testing, any other tests you think crucial?" -> identified as the highest-priority gap -> "start #1").** Since DD-079/DD-088, `dock2md md run` with `engine: openmm` wrote a real production trajectory (`production.dcd`) but `md_run_orchestrator.py` unconditionally skipped the entire `AnalysisEngine` stage -- no RMSD/RMSF/interaction-persistence/anything, for either apo or complex mode. `openmm_backend.py`'s own module docstring named two concrete reasons this was deferred: (1) no PBC-re-wrapping equivalent to GROMACS's `gmx trjconv -pbc mol -center` existed, and running RMSD/RMSF against an unwrapped trajectory could be silently wrong; (2) MDAnalysis warns `system.pdb` is "missing resid information."

**Real investigation, before any code was written (matching DD-065's own manual-verification-first discipline), against real, already-completed OpenMM trajectories (`d6a_complex_gromacs_vs_openmm_jz4`, `d6a_apo_3htb_long_protocol`):**

1. **Concern (1) turned out not to be a real blocker.** OpenMM's own `DCDReporter` (`openmm_backend.py`) is constructed with `enforcePeriodicBox=None` -- OpenMM's own documentation states this becomes molecule-center-aware wrapping whenever the simulated system is periodic (every real Dock2MD MD run is). Confirmed directly, not just from documentation: loading real `system.pdb` + `production.dcd` pairs in MDAnalysis gave a real protein radius of gyration (16.5 A = 1.65 nm) and protein-ligand center-of-mass distance (10.8 A), both physically sane and consistent with this project's own real GROMACS numbers for the same system class -- no broken-across-boundary artifact. No PBC-rewrapping subprocess step was needed at all.
2. **Concern (2) is real but narrower than it sounded.** The "missing resid" warning only affects WATER residues (a real, well-known PDB-format limitation: the 4-character resSeq field overflows for a system with >9999 residues, which every real solvated system has). Protein resids (1-163) and the ligand's own resnum were both confirmed correct and unique. Since every analyzer selects by `"protein"`/`"resname X"`, never bare `"resid N"`, this never reaches a real selection -- harmless for this checkpoint's scope.
3. **A real, previously-undiscovered THIRD bug was found in the process, blocking ligand identification.** `system.pdb`'s ligand was split into TWO residues: the real one (heavy atoms, correctly labeled, e.g. `A:JZ4:167`) and a second, wrongly-labeled `X:UNK:0` residue holding the ligand's OWN EXPLICIT HYDROGENS. Root cause, confirmed by direct test: `docked_ligand_mol`'s heavy atoms carry real `AtomPDBResidueInfo` (from the docked pose's own HETATM records), but its explicit hydrogens do not -- `Molecule.from_rdkit().to_topology().to_openmm()` itself does not lose residue info (confirmed: setting it on every atom beforehand produces one single, correctly-labeled residue). This does not affect the real MD physics (`SystemGenerator`/GAFF2/OpenFF template matching is molecule-based, not PDB-residue-name-based) -- a labeling defect in the written topology only -- but it is a real correctness hazard for anything identifying "the ligand" by residue name: a `"resname <LIG>"` selection would have silently missed the ligand's own hydrogens, corrupting interaction-persistence/ligand-COM without raising an error.

**Fix (`openmm_backend.py`):** new `_ensure_ligand_atoms_have_residue_info(mol)` -- propagates the one real, existing `AtomPDBResidueInfo` (from any atom that has one) onto every atom that doesn't, on a copy (never mutates the caller's `docked_ligand_mol`). Applied in `prepare()` before `Molecule.from_rdkit()`. A real, different, legitimate case was found and deliberately NOT treated as an error: a ligand mol built straight from a plain SDF (this project's own `test_openmm_backend.py` integration fixture, never routed through a real docked-complex's HETATM records) has NO residue info on any atom at all -- passed through unchanged in that case, since there is no inconsistency to fix and no real identity to invent from nothing.

**Feature (`openmm_trajectory_preparation.py`, new module):** `prepare_openmm_trajectory(prepared_system, simulation_run)` produces the exact same `PreparedTrajectory` contract `trajectory_preparation.prepare_trajectory` does for GROMACS -- `system.pdb` + `production.dcd` used directly (no PBC-rewrap subprocess needed, per finding 1 above), ligand residue name resolved via DD-105/107's own shared `detect_ligand_residue` detector against `system.pdb` (reused, not reimplemented -- works cleanly now that finding 3's fix removed the `UNK` ambiguity). Water/ions are deliberately NOT stripped (unlike GROMACS's version) -- every analyzer already selects by explicit MDAnalysis selection string, so their presence is harmless.

**`AnalysisEngine.run()`** gained an `engine: str = "gromacs"` parameter, dispatching to `prepare_openmm_trajectory` vs `prepare_trajectory`. `thermodynamics` (`gmx energy`) and `sasa` (`gmx sasa`) both orchestrate a real GROMACS subprocess directly against GROMACS-specific output -- no OpenMM-native implementation exists yet, so a new `DEFAULT_OPENMM_CAPABILITIES` (derived from `DEFAULT_CAPABILITIES`, the same one-source-of-truth discipline `DEFAULT_APO_CAPABILITIES` already established) excludes them, and requesting either explicitly under `engine: openmm` is refused with a clear, structured error (never silently ignored) -- both in `AnalysisEngine.run()` itself and, cheaper, at YAML config-load time (`md_workflow_config.py`, before any real `mdrun`/`Simulation.step()` runs). Every other default capability (RMSD/RMSF/radius of gyration/PCA/covariance/DCCM/ligand_com/DSSP/clustering/interaction_persistence) is pure MDAnalysis/PLIP, confirmed to have no GROMACS-subprocess dependency, and works unchanged.

**`md_run_orchestrator.py`:** the `if config.engine == "gromacs": ... else: print(...skipped...)` branch is gone -- one unconditional analysis stage for both engines now, passing `engine=config.engine` through.

Tests: `test_openmm_backend.py` (+5: the real bug reproduced and fixed, mutation-safety, no-op-when-already-correct, pass-through-when-nothing-to-propagate). `test_md_run_orchestrator_dispatch.py`: `test_engine_openmm_skips_analysis` replaced with `test_engine_openmm_runs_analysis` (the behavior this entry intentionally changes), `FakeAnalysisEngine.run()`'s signature updated for the new `engine=` kwarg. Full unit suite: 1918 passed, 2 skipped (net +11, zero regressions).

**Explicitly not done this checkpoint:** an OpenMM-native `sasa`/`thermodynamics` implementation (real, separate, unstarted work -- `gmx sasa`/`gmx energy` have no drop-in OpenMM equivalent); a receptor-side C-terminal-capping robustness fix (a real, different, already-documented OpenMM limitation -- `test_openmm_backend.py`'s own docstring already avoids the bundled example receptor and CID3152's receptor for this reason; independently re-encountered live during a real VAL-003 OpenMM comparison run this same session, not a new finding).

## DD-125 — [IMPLEMENTED] `prepare_charmm`'s OpenMM CHARMM-GUI path placed the ligand at the coordinate origin, not its real bound position

**Status: IMPLEMENTED, 2026-08-01.** Found running VAL-007's real GROMACS-vs-OpenMM comparison (a 3HTB/JZ4 CHARMM-GUI project, DD-090's native CHARMM path): the completed OpenMM run's `analysis/report.md` showed a ligand center-of-mass "displacement" of up to 9.8 nm and zero PLIP interaction features at frame 0 -- physically impossible for a fragment ligand meant to sit inside a small, single-domain protein's internal cavity throughout the run.

**Root cause, confirmed directly (not inferred):** the ligand's own center of mass in `prep/system.pdb` -- written BEFORE any minimization or dynamics -- was `(0.00006, -0.00002, -0.00004)` A, i.e. the coordinate origin, while the protein's own center of mass was `(22.4, -16.6, -9.3)` A. Minimum-image correction against the periodic box did not explain the gap (28-38 A residual even after correction), ruling out a PBC-wrap display artifact. Traced to `openmm_backend.py`'s `prepare_charmm()`: the real, protein-bound ligand (`charmm_gui_project.complex_pdb`, i.e. CHARMM-GUI's own `step1_pdbreader.pdb` -- confirmed to carry the correct crystallographic position, e.g. `(24.294, -24.124, -0.071)`) was deleted (`modeller.delete(ligand_residues)`) and replaced by a topology AND positions built entirely from `charmm_gui_project.ligand_sdf` (`ligand_molecule.conformers[0].to_openmm()`) -- CHARMM-GUI's own STANDALONE ligand-modeler export, confirmed to carry its own small, self-centered local conformer (coordinates spanning roughly -3 to +4 A) with no relation whatsoever to the complex's real coordinate frame. The SDF's role was only ever meant to supply chemistry/bond order (the complex PDB's own `HETATM` records carry no `CONECT` bonds) -- the implementation accidentally took BOTH chemistry and geometry from it.

**Fix:** the ligand's real positions are now captured from `complex_pdb` (`pdb.positions`, indexed by each ligand atom before `modeller.delete()` runs) and carried through to `modeller.add()` unchanged; the SDF continues to supply only `ligand_omm_topology` (bond order/chemistry). Because this requires atom index `i` of the SDF's topology to correspond to atom index `i` of the complex PDB's ligand residue, that correspondence is verified per-atom (never assumed): atom count must match exactly, and each pair's element must agree -- either mismatch raises a structured `PreparationError` naming both files and the exact position of the disagreement, rather than silently mismapping. Confirmed for VAL-007's real fixture: both files have an identical 9C/1O/12H element sequence in the same order.

A second, adjacent, purely cosmetic bug was fixed alongside it: the merged ligand residue's name defaulted to `UNK` (`Molecule.from_rdkit()` on an SDF with no `PDBResidueInfo` carries no residue name) instead of the real ligand resname -- never affected atom selection (callers resolve the ligand residue independently of this name), but was shipping a wrong name into every downstream report. Restored, scoped only to the residue(s) `modeller.add()` just introduced (never a blanket rename, in case an unrelated pre-existing `UNK` residue is ever present elsewhere in the topology).

**Scope note:** a new guard (`len(ligand_residues) != 1` raises `PreparationError`) was added alongside the fix. The previous code already mishandled a hypothetical multi-copy ligand (`modeller.delete()` would remove every copy, but `modeller.add()` only ever added one back) -- this converts that pre-existing silent-wrong-topology case into a loud, structured failure. No currently-supported fixture has more than one ligand copy, so this is a correctness improvement, not a behavior change for any real system.

Applies only to `OpenMMPreparationBackend.prepare_charmm()` (DD-090's CHARMM-GUI-specific path) -- `prepare()`/`prepare_apo()` (the GAFF2/OpenFF path DD-124 already fixed a related-but-distinct ligand-hydrogen-labeling bug in) and the GROMACS backend are both untouched.

**Validation:** fast unit suite, 1918 passed, 2 skipped, zero regressions. Real, slow, end-to-end integration test (`test_real_charmm_prep_and_full_simulation_all_four_stages`, the `charmm-gui-8471736604`/donepezil fixture, ~69 minutes of real chemistry + em/nvt/npt/production) extended with two new regression assertions and passed: (1) the prepared system's ligand resname survives the SDF-chemistry/complex-PDB-geometry merge; (2) the prepared system's ligand-protein center-of-mass distance is both physically sane (<10 nm) and within 1 nm of the distance independently computed straight from the complex PDB (never touching `prepare_charmm`'s own internals) -- a direct test of the real contract ("the prepared system preserves the experimental ligand placement"), not just a threshold check.

**Broader principle this confirms:** experimental geometry and chemical topology are independent data sources and must be preserved independently -- geometry comes from the experimental complex (a receptor PDB, a docked pose, CHARMM-GUI's own complex export), chemistry from a curated ligand representation (an SDF/MOL2 with real bond orders). This is not a new rule invented for DD-125; it is the same separation `prepare-complex` (DD-104), GAFF2 chemistry restoration, and `md run`'s own ligand handling already enforce elsewhere -- DD-125 is a case where one code path (uniquely among them) accidentally let one source answer both questions.

Related: DD-090 (the CHARMM-GUI native preparation path this fixes), DD-124 (the related-but-distinct GAFF2-path ligand-labeling bug, same investigation family: a real OpenMM-comparison run surfacing a ligand-identity defect), `VALIDATION_CORPUS.md` VAL-007 (the real run that surfaced this).

Related: `openmm_backend.py`'s own module docstring (the two originally-named blockers, now resolved/narrowed), DD-079/DD-080/DD-088 (the OpenMM backend this extends), DD-100 (the analysis suite this makes reachable from a second engine), DD-105/DD-107 (the shared ligand detector this reuses rather than reimplementing).

## DD-126 — [IMPLEMENTED] Batch Meeko ligand preparation: remove ~1.55 s of repeated process startup per ligand, changing scheduling and nothing else

**Context.** A controlled end-to-end performance investigation of the standalone docking pipeline established three things and rejected two optimizations. Dock2MD's `dock` command is comparable to an established AutoDock Vina workflow (~8–14 s/ligand depending on CPU count); Vina itself dominates that runtime; and neither affinity-map reuse nor reducing ETKDG conformers is worth doing for a Vina-based workflow. One opportunity survived: Dock2MD launches `mk_prepare_ligand.py` once per ligand, paying that process's fixed startup cost every time. For the interactive single-target user this is invisible against Vina's own runtime. For the large-scale virtual-screening user — thousands to millions of ligands, Dock2MD's primary target — it is hours of pure overhead.

Measured directly (this machine, `dock2md` env, Meeko 0.7.1, 20 ligands):

| route | wall | per ligand |
|---|---|---|
| 20 × single `mk_prepare_ligand.py` invocation | 32.64 s | 1.63 s |
| 1 × `--multimol_outdir` invocation | 1.61 s | 0.08 s |

Startup is ~1.55 s; the marginal per-molecule cost is ~0.03 s. **Break-even is two ligands.** The prepared PDBQT is byte-identical between the two routes, verified by `diff` and, in the test suite, by SHA-256.

Meeko already supports this natively: `--multimol_outdir` reads a multi-molecule SDF, writes one PDBQT per record, isolates per-molecule failures, and exits 3 on total failure and 4 on partial. No upstream change is required, and Dock2MD's deliberate "invoke Meeko's CLI, never import its internal API" boundary (DD-042) is preserved.

**Three behaviours of that CLI were verified by reading and exercising it, and each shapes the design.** *First, exit status is not a success signal:* an SDF record RDKit cannot parse is reported only as a `skipped: N` line on stdout, and the process still exits 0. *Second, `--multimol_prefix` is unusable here:* its names are `prefix-<counter>` where the counter advances only on successful writes, so index-to-ligand mapping silently shifts the moment any molecule fails. *Third, duplicate molecule names are silently disambiguated* to `<name>-again<n>` — which, had ligand identifiers been used as batch keys, would hand back the wrong PDBQT for a ligand rather than an error.

**What is decided.**

*Chunked streaming, as one mechanism rather than two modes.* Candidates stream as they always have; up to *k* accumulate; one `mk_prepare_ligand.py` launch prepares them; they are docked; the chunk's scratch is discarded. "Streaming" and "batched" are not competing architectures — they are `k = 1` and `k = N` of a single dial, and treating them as separate modes would have meant two code paths and two sets of semantics for one concern.

*The chunk is a scheduling unit, never a scientific one.* Membership carries no meaning; two ligands share a chunk only because they happened to be adjacent when a subprocess was launched. Nothing downstream may read chunk membership, chunk boundaries, or position-within-chunk as data. This is stated as an invariant below because it is the assumption a future reader is most likely to violate.

*`candidate_index` is the batch key.* Each record's `_Name` is `d2m-%08d` of the candidate index, so the output filename is unique by construction across an entire run. This is the same identity DD-058E already made canonical for resume and ranking state, and it is what makes Meeko's `-again<n>` path unreachable rather than merely unlikely. Ligand identifiers were explicitly rejected for this role: identifiers are descriptive metadata, `sanitize_identifier_for_filesystem` is deliberately lossy, and two distinct identifiers can therefore collide.

*Success is determined by reconciling artifacts, not by reading an exit code.* After the batch call, the set of PDBQT files actually written is compared against the set expected. A candidate with no output fails alone, at stage `engine_native_preparation` — the same stage and status it would have had unbatched — carrying the batch's diagnostics. Every other candidate proceeds. Where the exit code and the artifacts disagree, the artifacts win.

*A duplicate batch key is fatal to the batch, not a warning.* It cannot occur while keys derive from `candidate_index`, so if Meeko ever reports it, prepared files may have been swapped between ligands. Continuing would risk docking one compound's structure under another's identity, which is a scientific-integrity failure rather than a degraded result.

*The automatic policy is `min(32, remaining)`, and 32 is not frozen by this entry.* Chunks are never padded and never wait to fill: a five-ligand run does one call for five ligands, a 10,000-ligand run does 313 calls. 32 is chosen from the measured amortization curve — startup/32 ≈ 0.05 s is already below the marginal per-molecule cost, so larger chunks buy nothing while costing memory, discarded work on interruption, and worker load balance. The constant may change without a new decision **precisely because** no scientific result depends on it; that independence is the entire justification, and it is only true while the invariants below hold.

*No YAML key, and no user-facing option.* Batching is an internal optimization with provably preserved outputs, so users are not asked to think about it. A hidden `--prepare-batch-size <auto|int>` exists for benchmarking, bisecting, and reproducing historical runs; it is not in the main `--help` listing and has no `execution:` counterpart. `--prepare-batch-size 1` is **compatibility mode** — the supported way to reproduce exact pre-DD-126 behaviour — not merely "the old default". This follows the same CLI-only reasoning already applied to `keep_prepared_inputs`.

*Scope is the four Meeko-family runners* — Vina, Smina, GNINA, AutoDock4 — which share one preparation helper. rDock prepares in-process with no subprocess to amortize and keeps the default implementation. The DD-092 already-docking-ready PDBQT path skips preparation entirely and is untouched, as is `redocking_validation`'s single-ligand call.

*The batch API extends the existing `DockingRunner` protocol rather than introducing a second abstraction.* `prepare_ligands(batch)` joins `prepare_ligand`, with `prepare_ligands_sequentially` as the default implementation. `DockingRunner` is already the seam through which an engine supplies its own preparation — rDock exercises it in production today with a non-Meeko route — so a parallel `LigandPreparationStrategy` hierarchy would have been a second abstraction over one concern, ambiguous about which owns preparation. Any future backend (Open Babel, in-process RDKit, a GPU preparer) plugs into the protocol that already exists.

### Implementation invariants

DD-126 changes how many operating-system processes Dock2MD starts. It does not change what Dock2MD computes, in what order, or with what failure behaviour. Every property below is non-negotiable; a future chunking change that violates one is a bug, not a tuning decision, and needs its own entry.

| # | Invariant |
|---|---|
| I-1 | **Prepared file contents** — byte-identical at every chunk size (verified by SHA-256 across chunk sizes 1, 5, 17, 32 and 64 over one ligand set) |
| I-2 | **Docking inputs** — same file, same box, same flags reach the engine |
| I-3 | **Docking and ranking order** — candidates are processed in `candidate_index` order; chunk boundaries are not inferable from any output |
| I-4 | **Candidate identity** — `candidate_index` is derived from library position, never from chunk number, worker, batch position, or a temporary filename |
| I-5 | **Ranking and every score-derived output** |
| I-6 | **Per-candidate failure isolation** — one ligand's preparation failure fails that ligand at stage `engine_native_preparation` and affects no other. Batching never introduces all-or-nothing semantics |
| I-7 | **Resume semantics** — keyed entirely by `candidate_index`; chunk boundaries are invisible to resume, so a resumed run may re-chunk completely differently and must produce the same result. Prepared files remain discardable derived artifacts |
| I-8 | **Retained workspace layout** — a candidate workspace preserved by `--keep-prepared-inputs` contains the same files under the same names whether or not preparation was batched. The per-candidate SDF is therefore still written per candidate; the batch SDF lives in throwaway scratch |
| I-9 | **Output filenames and artifact paths** |
| I-10 | **Progress semantics** — progress is reported per compound, monotonically, in the existing `Progress: N/M compound(s) complete.` form. Chunk vocabulary is never exposed; only the timing of those lines may change, since completions now arrive in bursts |
| I-11 | **Determinism** — same inputs, same outputs, run to run and chunk size to chunk size |

One further invariant is an *engineering* one rather than a scientific one — violating it wastes time without corrupting anything, so it is listed separately:

| # | Invariant |
|---|---|
| I-12 | **Performance monotonicity** — for any workload, batched preparation issues no more `mk_prepare_ligand.py` invocations than the unbatched route would (`ceil(n/k) <= n` for all `k >= 1`). It states the obvious in order to catch a future change that batches inefficiently — re-launching per ligand inside a chunk, or splitting a chunk needlessly — which would otherwise be invisible, since every scientific invariant above would still hold |

The logical execution model remains the **candidate**, not the chunk. Workers receive chunks because a chunk is what amortizes a process launch; everything they report, and everything the coordinator applies, is per candidate.

**Rejected alternatives.**

1. *A mode enum* (`performance: {strategy: auto | streaming | batched}`). Two names for one dial: `strategy: streaming` is exactly `k = 1`. It would have added a second concept and a second set of semantics for a single integer.
2. *An intent-shaped key* (`execution: {workload: {screening: true}}`). It asks users to declare something Dock2MD can already observe, and would commit the project to future behaviour (GPU, caching) that the key would then be expected to select. Worth revisiting only once there is a second knob for intent to choose between.
3. *A ligand-count threshold policy.* Break-even is two ligands and output is byte-identical, so no regime exists where the unbatched route is preferable. A threshold would be complexity that never changes the answer.
4. *`--multimol_prefix` for naming*, and *`--multimol_targz` for output* — the first because its counter does not track input position under partial failure, the second because it adds a decompression step for no local benefit.
5. *Importing Meeko's `MoleculePreparation` in-process.* Theoretically the fastest option: it removes startup entirely rather than amortizing it. Rejected because it crosses the DD-042 boundary that keeps Meeko's internal-API churn from silently breaking Dock2MD, and because batching already captures ~95% of the available gain.
6. *Shipping a disabled `PreparedLigandCache`.* A cache whose real requirements — key derivation, invalidation, concurrent access — cannot be known until it is built would constrain the eventual design more than an empty seam does. The seam is reserved instead; see below.

**Enabled, not built.** Each of these becomes a local change rather than a redesign, and none is in scope here:

* *Prepared-ligand caching* — `prepare_ligands` returning `dict[candidate_index, path-or-error]` is already the cache seam. A cache is a decorator over that signature: serve hits, prepare only the misses in one call, merge, return the same mapping.
* *Asynchronous preparation* — preparing chunk *i+1* while docking chunk *i* is a scheduling change over the same unit.
* *Distributed preparation* — a chunk is self-contained (SDF in, PDBQT directory out) and shippable to another host as-is.
* *Parallel docking* — already exists (DD-058D); the chunk composes with it as the pool's task granularity rather than competing with it.

**A consequence of having two preparation entry points, stated explicitly.** For the four Meeko runners, overriding or stubbing `prepare_ligand` alone is no longer sufficient: the batched route goes through `prepare_ligands`, which does not call it. This surfaced during implementation, in a resume test that stubbed `prepare_ligand` and then found the real Meeko running against its mock ligands. The rule is: an engine that overrides `prepare_ligands` owns both paths and must keep them equivalent, and anything substituting preparation behaviour (a test, a future backend) must address the same entry point the run will actually take. Engines that keep the default `prepare_ligands_sequentially` are unaffected, since it is defined in terms of `prepare_ligand`. This is the cost of the batch API, accepted knowingly: the alternative — routing batches back through the per-ligand method — would have defeated the entire purpose.

### Evidence

The argument for DD-126 rests on three independent kinds of evidence, deliberately separated because each can fail without the others noticing.

*Correctness — the pre-existing suites.* The strongest evidence here is not the new tests but the old ones. `tests/integration/test_run_engine_parallel.py`, `tests/integration/test_run_engine_resume.py`, `tests/integration/test_run_engine_retention_real.py` and `tests/unit/test_run_engine_broken_pool.py` all predate chunking and were written to pin DD-058C/DD-058D/DD-058E, so they constitute an independent regression check rather than confirmation bias — none could have been shaped to accommodate this change. All pass unmodified in substance. `test_run_engine_parallel.py` matters most: it already asserted that a sequential and a parallel run produce identical outputs, which is an externally-authored check of I-1, I-3 and I-5.

Exactly one pre-existing file needed editing, and only for a signature: the `BrokenProcessPool` tests substitute their own crashing implementation of the per-candidate worker, which now also receives its candidate's completed preparation. Those stand-ins were made argument-tolerant so that what they pin stays behaviour — pool reconstruction happens once, no compound is lost or duplicated, repeated failure aborts — rather than an internal helper's exact signature. Those tests also became *stronger* rather than weaker: a crash now destroys a whole chunk's task, so their no-duplicates assertion covers chunk replay, not merely single-candidate replay.

*Equivalence — chunk size is scientifically irrelevant.* `tests/integration/test_dd126_chunk_equivalence.py` prepares thirteen chemically varied ligands at chunk sizes 1, 5, 17, 32 and 64 with a real `mk_prepare_ligand.py`, and asserts SHA-256 equality across all five, against compatibility mode (`k = 1`) as the reference. The sizes are chosen to be awkward: 5 and 17 do not divide thirteen, and 64 exceeds it. The same file also checks the batched route against `prepare_ligand`'s still-live per-ligand route, and that a retained workspace holds identical files either way (I-8). This test is what licenses the automatic policy, the freedom to change the default 32 without a new decision, and the choice not to expose any of it.

*Optimization — the batching actually batches.* `tests/unit/test_dd126_chunk_scheduling.py` asserts I-12 as a specification rather than a benchmark: N ligands at chunk size k cost exactly `ceil(N/k)` preparation calls (1 for 5 ligands, 1 for 32, 2 for 64, 3 for 65, and 5 for 5 in compatibility mode), with no chunk padded and no ligand carried twice. This is the only invariant whose violation is otherwise *silent* — an accidental de-optimization would leave every scientific invariant intact while quietly costing hours on a screening run. The same file pins chunk replay across a real worker crash, per-candidate failure isolation inside a batch, and the defensive guard that aborts a run if a chunk ever returns a result count that does not match its candidate count.

**Principle this establishes.** A performance change must be able to prove it is a performance change. Batching was adopted only because the artifacts it produces are byte-identical to those it replaces, and that equivalence is asserted permanently by a test rather than argued once in review. The invariant table above, not the batching mechanism, is this entry's durable content: it defines exactly what future optimizations may change (how work is scheduled) and what they may never change (what the work produces).

Related: DD-042 (the Meeko-CLI-not-internal-API boundary this preserves), DD-058C/DD-058D (per-compound result application and the `workers` pool this chunks), DD-058E (`candidate_index` as canonical execution identity, and the resume model left untouched), DD-058H (identifiers are metadata, not filesystem paths — the reason they are not batch keys), DD-092 (the docking-ready-PDBQT path that skips preparation entirely).

## DD-127 — [IMPLEMENTED] One configuration vocabulary for v1.0: migrate every shipped template to schema v2, rename the v1 example, and close the discoverability gaps found by the 2026 Q3 audit

**Status: IMPLEMENTED, 2026-08-02.** Supersedes two explicit rejections recorded under DD-074 (see "What this supersedes" below) — it does not overturn them retroactively, it ends the condition they were conditional on.

**Trigger.** Three independent external-style reviews of `workflow_advanced.yaml` converged on presentation complaints (header length, `DD-xxx` identifiers in user-facing comments, documentation paths inside YAML). Verifying those claims against source found the presentation issues real but secondary, and surfaced two classes of problem no reviewer saw, both of which are recorded in `docs/DISCOVERABILITY_AUDIT_2026Q3.md`: capabilities that are implemented and schema-accepted but appear in no shipped template, and a ranking vocabulary that is split across the shipped template family.

Two of the three reviews additionally recommended changes based on premises that are false against current source — a rename of a `ligand:` key inside the autobox block that is already named `autobox_receptor_ligand` (`workflow_config.py:138`), and a centroid-based bounding box for a proposed residue-autobox feature, which would place residues near the selection's edge outside the search box. Neither is adopted. Recorded here because the same recommendations will recur.

**What is decided.**

*One vocabulary.* Every shipped `workflow_*.yaml` template declares `meta.schema_version: 2` and uses the current ranking vocabulary only. A user moving from `workflow_minimal.yaml` through `workflow_standard.yaml` to `workflow_advanced.yaml` encounters one language for one set of concepts. The v1 vocabulary and `schema_version: 1` remain fully supported by the parser (`_MIN_SUPPORTED_SCHEMA_VERSION = 1`, deprecation warnings only, never affecting parsing or ranking); what ends is v1's presence in the *recommended* examples, not its support.

The migration carries no behavioral risk: `important_residue_coverage` and `interaction_similarity` are pure aliases resolving to the same internal constants as `key_contact_satisfaction` and `fingerprint_similarity` (`workflow_config.py:196-197`). Cost is asymmetric and was measured before approval — `workflow_minimal.yaml` has no ranking vocabulary at all (one-line change); `workflow_standard.yaml` has none but uses the superseded flat `metrics:` list shape; only `workflow_property_ranking.yaml` requires real translation (`key_contacts`, `fingerprint_reference`, `fingerprint_similarity`, `key_contact_satisfaction`, `interaction_type`, flat `weights:`).

*The v1 example is renamed, not deleted.* `docs/examples/workflow.yaml` becomes `docs/examples/workflow_legacy_v1.yaml`. The file keeps its content, its role as the pinned complete-v1-schema reference, and its regression test; only its name changes, because a file named `workflow.yaml` sitting in `docs/examples/` reads as "use this" regardless of any banner inside it. The v1 code path remains supported, so the fixture retains its value.

*Discoverability gaps are closed in the same pass.* Per the audit's recommendations 1, 2, 4, 5 and 6: `execution.workers`, `num_modes` and `ga_num_evals` gain template presence; `run_manifest` is exposed in every workflow template rather than two of five; pose selection is cross-referenced from the docking templates; and the `selection:` versus `score_gate:` asymmetry is stated inline as deliberate.

*Target-specific gates ship disabled.* `score_gate.enabled` and `complex_requirements.enabled` become `false` in both `workflow_advanced.yaml` and `workflow_standard.yaml`, with the example thresholds and residues preserved verbatim as illustrations. An absolute docking-score cutoff is not transferable across targets — fragment libraries, kinases and GPCRs occupy different score ranges — so a template copied to a new target currently discards compounds silently. The examples are worth keeping; their being active is a defect.

*Presentation.* Headers compressed to operational guidance; `DD-xxx` identifiers, migration essays and documentation paths removed from user-facing comments across all five templates. The comment-density and section-ordering conventions are otherwise preserved. This part of the change is cosmetic by construction and touches no key names.

**What this supersedes.** DD-074 recorded two rejections: migrating `docs/examples/workflow.yaml` to the new vocabulary, and migrating `workflow_minimal.yaml`/`workflow_standard.yaml` to `schema_version: 2`. Both were correct at the time and both were scoped, not principled — the stated reasoning was that the checkpoint's own scope named only `workflow_advanced.yaml`, and that v1 remains supported "through Release N+1."

That reasoning was re-affirmed as recently as 2026-07-31, on the explicit ground that a compatibility window does not expire merely because time passes; it expires when the project decides it has. This entry is that decision, made for a stated reason (a v1.0 public interface should present one language) rather than inferred from elapsed time. v1 parser support is explicitly *not* being ended here — only its presence in the recommended examples.

**Deferred, deliberately, each to its own decision.** Recorded so they are not folded into this pass:

1. *GNINA scoring terminology.* `gnina_score` (selects which score the threshold applies to, `workflow_config.py:1577`) and `cnn_scoring` (a runner passthrough) are two similarly-named keys in the same `docking:` section with different meanings. Exposing both would advertise the ambiguity rather than resolve it. Only `gnina_score` appears in templates until a decision is made to merge, rename, or explicitly disambiguate them.
2. *Ligand key naming.* Six ligand-related keys (`ligands`, `ligand`, `ligand_dir`, `ligand_reference`, `autobox_ligand`, `autobox_receptor_ligand`) are each individually correct but have drifted across entry points. API consistency work, not an opportunistic rename.
3. *`pose:` on the run path.* The grammar, parser and `unit: compound | pose` semantics already exist on the analysis path; extending them to `dock2md run` changes what a `final_ranking.csv` row denotes and therefore needs its own checkpoint.
4. *YAML exposure of `keep_prepared_inputs` and population-aware selection.* Both are CLI-only today, the first by explicit prior scope decision (`workflow_config.py:1654`).
5. *`admet_prediction` → `admet_filter`.* Agreed in intent. It is a live key referenced across `workflow_config.py`, `resume.py`, `admet_backend.py` and run manifests, so it requires an alias-with-deprecation migration, not a rename.
6. *`autobox_residues`.* A genuine gap — users frequently know active-site residues without coordinates or a reference ligand. Must be computed from per-axis coordinate extrema plus padding, consistent with `reference_box.py`, never from a centroid, and needs explicit policy for chain ambiguity, insertion codes, alternate locations and non-protein residues.
7. *A complexes-entry workflow template.* `workflow_existing_docking.yaml` already documents this hole ("Already have reconstructed complexes instead of docking output? ... no YAML form yet — CLI only"). Every major user journey deserves a YAML form; this one lacks it.

**Principle this establishes.** Discoverability is a completion criterion, not documentation polish. A capability that is implemented, tested, schema-accepted and described in the reference manual is still effectively missing if no shipped template mentions it, because users learn a configuration interface by copying a template and editing it. `docs/DISCOVERABILITY_AUDIT_2026Q3.md` carries a reusable checklist to be applied before any new capability is considered complete.

Related: DD-074/DD-074A/DD-074C (the vocabulary this completes the adoption of, and whose scoping rejections this supersedes), DD-052/DD-052B-1/DD-052C (`meta.schema_version` and the `enabled` convention), DD-053 Part B (the pose-selection grammar this makes discoverable), DD-055/DD-056 (property/ADMET filtering), DD-058B/DD-058D (`timeout`, `execution.workers`), DD-060B (binary overrides), `docs/DISCOVERABILITY_AUDIT_2026Q3.md` (the audit that drove this entry).

**Validation.** Full unit suite: 1918 passed, 2 skipped, zero regressions. All four docking-execution templates (`workflow_minimal`, `workflow_standard`, `workflow_property_ranking`, `workflow_advanced`) were additionally loaded through the real `load_workflow_config` parser and each reported `schema_version=2` with an **empty** `deprecation_warnings` tuple — the substantive check, since every superseded form (`key_contacts`, `fingerprint_reference`, `fingerprint_similarity`, the flat `metrics:` list) emits a warning when present. An empty tuple across all four is direct evidence that no superseded vocabulary survives in any shipped template, rather than merely that the files still parse.

**Three stale test assertions were found and corrected, one of them causally significant.** `test_advanced_template_demonstrates_every_capability` asserted `"execution" not in doc`, on the grounds that DD-052's reserved namespaces were "not implemented yet." That was true when written and false from DD-058D onward, but the assertion was never revisited — so the test actively enforced audit finding F1, guaranteeing that parallel execution could never appear in a template no matter how obviously it belonged there. It now asserts the opposite (`execution` present, carrying `workers`), while continuing to require the genuinely-unimplemented `extensions` namespace to stay absent. The other two encoded the pre-DD-127 schema split (`2 if template == "advanced" else 1`) and now require 2 uniformly.

This is worth recording as a pattern, not just a fix: a test written to pin a decision will keep enforcing that decision after it is superseded, and unlike a stale comment it does so silently and successfully. When a design decision changes, the assertions that pinned the old one are part of the change's surface area — searching for them is not optional cleanup.

## DD-128 — [PARTIALLY IMPLEMENTED — `autobox_residues` shipped, `autobox_complex` deferred] Two more autobox modes: from named binding-site residues, and from a protein–ligand complex

**Status: PROPOSED, 2026-08-02. Design investigation only — no implementation, no schema change, no template change.** Opened as its own entry rather than folded into DD-127 because both modes are real capability additions with genuine policy questions, not template presentation. DD-127 deferred them; this records what actually has to be decided.

**The gap.** Dock2MD offers three box definitions today: explicit `center`/`size`, `autobox_ligand` (a standalone coordinate file), and `autobox_receptor` (the receptor's own bound ligand). Two common situations fit none of them.

First, the user knows the site by *residue*, not by coordinates. Papers describe binding sites exactly this way — "docking was centered on His41, Cys145 and Glu166" — and a user reproducing that work has residue names, no reference ligand, and no coordinates. Today they must open a viewer, pick atoms and transcribe numbers by hand, which is both laborious and unrecorded: the resulting box carries no provenance connecting it to the residues that motivated it.

Second, the user has a protein–ligand *complex* and wants the box from the ligand inside it. `autobox_receptor` covers the case where that complex IS the docking receptor, but not the case where the box comes from a separate reference complex — a crystal structure, a previously docked pose, a CHARMM-GUI export — while docking proceeds against a different (e.g. apo, or mutated) receptor.

**Both modes reduce to atom selection.** `reference_box._box_from_coordinates()` already computes per-axis extrema plus padding (`center = (min+max)/2`, `size = (max-min) + 2*padding`, default 4.0 A matching Smina) and is generic over any coordinate list. Neither mode needs new box mathematics; each needs a rule for which atoms to hand it. This must be reused, never reimplemented — an external review of this feature proposed a centroid-plus-padding box instead, which is wrong in a way that fails quietly: a centroid box can place the very residues that defined it outside the search space, and nothing about the resulting run announces that.

**Mode A: `autobox_residues`.** Open questions, none of which should be settled by implementation convenience:

1. *Chain qualification.* `A:ASP183` is unambiguous. A bare `ASP183` should resolve only when exactly one receptor residue matches, and otherwise fail naming every candidate — the existing `_split_residue_token`/`_resolve_residue_key` policy (DD-050 §5), reused rather than re-invented.
2. *Bare residue numbers* (`183`). Convenient and requested, but `183` in a homodimer names two residues, and the failure is silent — the box just quietly straddles both copies. Recommendation: accept only on unique resolution, with an error that names the competing chains. An open question is whether to accept them at all, since unlike a bare residue *name* a bare number carries no self-check: a typo'd number usually still resolves to some residue.
3. *Atom selection.* Protein heavy atoms only by default. Hydrogens vary with protonation and waters/additives would enlarge the box unpredictably.
4. *Insertion codes and alternate locations.* Both already have project-wide policy (DD-114/DD-121); this must follow it, not add a third convention.
5. *Sanity bound.* Residues spread across distant subsites produce a box enclosing everything between them — technically correct, scientifically useless, and slow. Needs a maximum-extent check that refuses rather than silently docking into a box the size of the protein.
6. *Non-protein residues.* Whether a nucleotide, cofactor or metal may be named at all.

**Mode B: `autobox_complex`.** The box comes from a supplied complex, independent of the docking receptor. Open questions:

1. *Ligand identification.* Should reuse `identify_receptor_bound_ligand` (DD-107/DD-108) so BioLiP exclusion and covalent-linkage handling stay consistent with every other entry point.
2. *Disambiguation key.* When several candidates exist, an explicit override is needed. `ligand:` is wrong — that name means the docking ligand everywhere else. The reviewer-suggested `autobox_ligand_id` was proposed to fix an ambiguity that does not exist (the current receptor-mode key is already `autobox_receptor_ligand`), so the real question is only what the *complex*-mode override should be called and whether it takes DD-109's fully-qualified `CHAIN:RESNAME:RESNUM` form or DD-105's bare-resname form. Consistency with those two is the constraint, not novelty.
3. *Relationship to the existing modes.* `autobox_complex` with the receptor as its own argument is exactly `autobox_receptor`. Whether that makes `autobox_receptor` a documented special case, an alias, or simply a separate mode is a genuine API decision — four box modes with an overlap is worse than three with a clear one.
4. *Coordinate-frame validation.* The complex must share the receptor's frame. This is the same trap `autobox_ligand` already warns about (a ligand redownloaded from PubChem/ChEMBL/ZINC carries a different frame), and the failure mode is identical: a plausible-looking box in the wrong place. Whether this can be *detected* rather than only documented is worth investigating — a box with no receptor atoms inside it is a strong signal.

**Cross-cutting.** Both modes are mutually exclusive with the existing three; the count-based conflict check (`workflow_config.py` ~:875) extends naturally. Both must record their inputs in the run manifest — selected residues or ligand identity, atom count, resolved centre and size, padding, and mode — so a box is reproducible from the manifest alone. That provenance is arguably the larger win over hand-transcribed coordinates, independent of the convenience.

**Deliberately unresolved.** Whether these are new `box:` keys alongside the current ones, or whether the whole block moves to an explicit `autobox: {mode: ..., ...}` discriminated form. The latter reads better with five modes and is what an external review proposed; it is also a breaking change to a public interface immediately after DD-127 stabilized it. Recommendation is to decide this before implementing either mode, since it determines both.

**Not in scope.** Pocket detection (fpocket-style), box optimization, and multi-site boxes. All three are real, none is this entry.

Related: DD-054D (`autobox_receptor`, the mode this generalizes), DD-050 §5 (residue-token resolution to reuse), DD-105/DD-107/DD-108/DD-109 (ligand identification and override forms to stay consistent with), DD-114/DD-121 (altloc/insertion-code policy), DD-127 (which deferred this and records why it is separate), `reference_box.py` (`_box_from_coordinates`, the primitive both modes must reuse).

## DD-129 — [IMPLEMENTED] `TrajectoryInteractionAnalyzer` fed PLIP raw, periodic-image-inconsistent coordinates for OpenMM trajectories

**Status: IMPLEMENTED, 2026-08-02.** Found running VAL-007's post-DD-125 OpenMM rerun (3HTB/JZ4, CHARMM-GUI native path): the completed run's `analysis/report.md` reported **zero interaction-persistence features in every one of 10 frames**, despite DD-125 having already been verified to place the ligand at its real, physically bound position.

**Root cause, confirmed directly.** OpenMM's `DCDReporter` (DD-124's own finding) wraps each molecule independently into the primary periodic cell — it does not guarantee two different molecules (e.g. ligand and protein) land in the *same* periodic image. Measured directly on the real VAL-007 trajectory: raw minimum ligand-protein atom distance at frame 0 was **34.5 A**; applying minimum-image correction to the identical coordinates gave **2.03 A** — a real, close contact. `trajectory_interactions.py`'s `TrajectoryInteractionAnalyzer.run()` wrote each frame's complex atoms straight from MDAnalysis (`complex_atoms.write(pdb_path)`) with no PBC re-centering step, so PLIP received the raw, cross-image representation and correctly (from its own perspective) found no contact in geometry that looked like two molecules ~34 A apart.

This does not affect GROMACS trajectories: `prepare_trajectory` (GROMACS path) already runs `gmx trjconv -pbc mol -center` upstream, so `TrajectoryInteractionAnalyzer` has only ever seen PBC-whole, protein-centered frames on that path. Nor does it affect RMSD/RMSF/radius-of-gyration/PCA/DCCM/DSSP (protein-only or intramolecular selections, immune by construction) or `LigandCOMAnalyzer` (a rigid-body-aligned *relative* displacement against its own frame-0 reference — a constant per-frame periodic offset cancels out of that calculation; confirmed by inspecting `ligand_dynamics.py`'s `align.AlignTraj`-based implementation).

**Fix (`trajectory_interactions.py`):** new `_recenter_on_protein(u, protein_selection)`, called once per analyzer run immediately after the `Universe` is constructed, before the frame-write loop. Uses MDAnalysis's own, tested `transformations.center_in_box(protein, wrap=True)` + `transformations.wrap(u.atoms, compound="residues")` — never a custom minimum-image reimplementation. `compound="residues"` was chosen deliberately over `compound="fragments"` because OpenMM's own `PDBFile.writeFile` emits `CONECT` records only for the ligand, never the protein backbone (confirmed: `grep -c "^CONECT" system.pdb` matches exactly the ligand's own atom count) — `fragments` requires bond-derived connectivity the protein does not have here; `residues` needs only the topology's own residue grouping, always present. No-op (within floating-point noise) for an already-centered/PBC-whole GROMACS trajectory, and applied unconditionally rather than branching on engine, so any future backend/config that produces a split-image trajectory is protected too.

**Verification, real data, not just synthetic.** Re-ran `TrajectoryInteractionAnalyzer.run()` directly against the actual VAL-007 OpenMM trajectory (same `system.pdb`/`production.dcd`, no re-simulation) with the fix applied: interaction-feature count per frame went from **0/frame (all 10 frames) to 5-8/frame**. Per-residue occupancy now recovers 6 of GROMACS's 7 dominant hydrophobic-cavity contacts (Ala99, Leu84, Phe114, Leu91, Phe153, Val87, Leu118) at a comparable (10-frame-resolution) occupancy range. The two GROMACS H-bond anchors (Ile27 100%, Asp70 99%) are not reproduced at this sampling depth (10 frames vs. 101) — reported as insufficient evidence to distinguish sampling depth from a backend difference, not claimed either way. The same OpenMM trajectory was analyzed before and after the DD-129 correction; only the analysis export changed — trajectory and simulation were never re-run, so interaction recovery is attributable to the fix, not to a different run.

**Tests:** new `tests/unit/test_trajectory_interactions.py` — a synthetic, minimal `MDAnalysis.Universe.empty()` fixture with a ligand-like residue deliberately placed one full box-length away from a protein-like residue (reproducing the real OpenMM per-molecule-wrap behavior without needing a real trajectory or PLIP call); asserts `_recenter_on_protein` brings the two within 2 A of each other (from a raw >5 A), and a second test asserting the function is an exact no-op when the protein selection matches no atoms. Fast unit suite: 1908 passed, 14 skipped (this worktree's own baseline; skip count reflects real-binary/fixture availability, not a regression), zero failures. Real, slow, GROMACS-backed integration suite (`test_analysis_engine_real.py`, including `test_interaction_persistence_reference_frame_is_self_identical`): unaffected, confirming the fix is a verified no-op on the already-correct GROMACS path.

**Explicitly not done this checkpoint:** distinguishing the H-bond-anchor discrepancy (backend vs. sampling depth) — would need a longer OpenMM production run, deliberately deferred given this machine's CPU-only OpenMM/CHARMM performance (CHARMM36's CMAP correction measured at roughly 3x slower per atom-step than the GAFF2/AMBER systems on OpenMM's CPU platform, no GPU available). Re-running VAL-003–006's own OpenMM interaction-persistence output against this fix (those runs predate DD-124 entirely and would need a full rerun, not just re-analysis, to benefit) is also out of scope here.

**Interaction with prior DDs.** DD-124 introduced OpenMM trajectory analysis and correctly identified the PBC-wrap-by-molecule behavior as *usually* harmless (confirmed at the time for RMSD/Rg/etc.) but did not anticipate the cross-molecule-image case this entry fixes — narrows, not contradicts, DD-124's own finding. DD-125 fixed a *different*, upstream defect (wrong absolute ligand position at preparation time); this entry is downstream and independent. No interaction with DD-126/127/128 (Meeko batching, YAML vocabulary, autobox design respectively — different subsystems entirely).

**Taxonomy implication.** Does not fit any existing class. Not `COORD.*` (no coordinate is individually wrong — DD-125's `COORD.ORIGIN_COLLAPSE` remains the correct, distinct class for an actual wrong position). Not `BACKEND.*` (no cross-backend physics disagreement). Proposed new area in `validation/failure_taxonomy.yaml`: **`ANALYSIS.PERIODIC_IMAGE_MISMATCH`** — "Physically adjacent atoms represented in different periodic box images at an analysis stage, causing an absolute-distance-based check to misreport" — consistent with the taxonomy's existing pipeline-stage organizing principle (`BACKEND`, `TOPOLOGY`, `SIMPREP` are all stage-named, not physics-named).

Related: DD-124 (the OpenMM trajectory-analysis integration this fixes a gap in), DD-125 (the related-but-distinct, upstream preparation-stage defect found in the same VAL-007 investigation), `VALIDATION_CORPUS.md` VAL-007, `VALIDATION_FRAMEWORK.md` W15/W22 (pathway table entries this updates).
### DD-128 addendum — `autobox_residues` bypassed resume compatibility (2026-08-03)

Found by the cross-DD audit of DD-127→DD-134, not by a user report. `resume._snapshot_effective_config` — the scientific-configuration fingerprint DD-058E decision 9 compares before allowing a resume — listed `box_center`, `box_size`, `box_padding`, `autobox_ligand`, `autobox_receptor` and `autobox_receptor_ligand`. It did not list `autobox_residues`. The fourth box mode was the only box **input** absent from it.

The consequence is a genuine reproducibility defect rather than an inconvenience. Resuming a run with a changed binding-site residue list passed the compatibility check silently, then appended compounds docked against a *different search box* to the same `interactions.csv` and `final_ranking.csv`. Nothing in the outputs records which rows came from which box, so the resulting dataset is not merely inconsistent, it is unauditable after the fact — exactly the failure decision 9 exists to make impossible, and the reason it refuses by default rather than best-efforting.

**Why it happened, which is the part worth keeping.** DD-128 added a box mode by editing `BOX_MODE_NAMES`, `RunConfig`, the YAML parser, `reference_box.py` and `BoxProvenance` — every place that *computes or records* a box. The resume fingerprint is none of those; it is a place that *compares* configuration, and nothing connected the two lists. DD-132's own lesson applies directly and was not applied far enough at the time: message-based and computation-based audits find duplicated text and duplicated derivation, but they do not find a list that silently needs to stay parallel to another list.

So the fix is not only the missing line. `tests/unit/test_resume.py` now asserts the **completeness property** — every box input on `RunConfig` appears in the snapshot — rather than adding a seventh hand-written key assertion. A per-key test would have to be remembered again for the fifth box mode, which is the same failure mode one layer up.

Manifest provenance was **not** affected and needed no change: `BoxProvenance` has carried `residues` and the `binding_site_residues` mode since DD-128 shipped, so the run manifest always recorded which residues produced the box. The gap was specific to resume comparison.

**Scope.** One key in one function, plus the property test. `autobox_complex` remains deferred as this entry's parent records; when it lands, the completeness test above fails until its input is added, which is the intended behaviour.

Related: DD-058E decision 9 (the compatibility check this restores completeness to), DD-132 (the single-owner discipline whose limits this illustrates), DD-134 (whose own snapshot addition prompted the audit that found this), `docs/INTERFACE_CONSISTENCY_AUDIT_2026Q3.md`.

## DD-149 — [IMPLEMENTED] A coordinate that cannot fit its column is refused at the point of writing, and the refusal names Dock2MD as the writer

**The defect.** `PDBFormatter.atom_line` guarded `math.isfinite` and nothing else. `%8.3f` does not truncate in Python, it *widens*: a coordinate past 9999.999 renders as nine characters and pushes every following column one place right, so occupancy, B-factor and the element symbol all move with it. NaN was refused; 10000.0 produced an 81-column line with no error at all. Found by NEG-010 (DD-147).

**Rejecting, not clamping or reformatting.** Three options existed and only one is defensible. Clamping moves an atom silently, which is the same class of defect one layer down — the conservation claim says coordinates are preserved to stated precision, and a clamp violates it while looking like a fix. Switching this one file to a wider format produces something the rest of the toolchain, and every other program that reads fixed-column PDB, cannot parse. So the write is refused. A coordinate this far from the origin is almost always a unit error or an unintended translation rather than a real position, which is also why the refusal says so.

**The message is half the fix.** DD-147's finding was not only that the file was written, but that the damage surfaced much later as `Unable to parse receptor '<path>'` — a message that blames the input file for corruption Dock2MD introduced. The refusal therefore opens with "Dock2MD cannot write …", names the atom and residue, the axis, the offending value, the representable range, and what usually causes it. `CoordinateFieldOverflowError` subclasses the existing `WriterError`, so callers already handling that keep working; the specific class is an addition, not a reclassification.

**The bound is checked by rendering, not by comparing against a literal.** The real question is "does this round up to 10000.000", and whether a given decimal does depends on its binary representation — 9999.9995 is stored as slightly less than itself and still renders as `9999.999`. Asking the formatter the same question the writer will ask it means the two cannot disagree. A literal comparison would be a second, approximate implementation of the same rule, which is precisely the shape DD-132 exists to prevent.

**Scope: the class, not the instance.** `topology_merge.py` injects coordinates into `.gro` and `.pdb` files through its own inline format strings, bypassing `PDBFormatter` entirely, and had the identical overflow in both. Fixing only the writer would have left the same defect live in the module that runs immediately before MD, which is where a unit error is most likely to originate — that file is the one place in the codebase that divides by ten to convert angstrom to nanometres. The guard is repeated at each site rather than inherited, because there is no shared call path to inherit it from; it lives in `constants.py`, which already owns `PDB_ATOM_FORMAT` and the column slices, so the rule sits with the format it protects.

**What is deliberately not guarded.** Occupancy and B-factor have the same fixed-width exposure through `%6.2f`, and are left alone. No negative control covers them, no defect has been observed there, and adding a guard on the strength of an argument rather than evidence is what the infrastructure freeze exists to stop. Recorded here as a named, unclaimed gap rather than fixed speculatively — the next negative control that exercises it is the trigger.

**Verification.** NEG-010 moves from a failing control to a passing one and is promoted into the pinned regression set, discharging DD-147's obligation; all four implemented negative controls now refuse correctly. `test_coordinate_field_overflow.py` pins the refusal on each axis independently, the boundary values that must still be accepted, the columns that previously shifted (read individually, since column shift was the actual failure mode), the surviving non-finite guard, and the message properties. Full suite: 2,752 passed, 0 failed.

Related: DD-147 (the negative control that found this, and the promotion rule discharged here), DD-148 (the sibling defect, same `BEHAVIOR.UNACTIONABLE_MESSAGE` shape in the parser), DD-132 (one owner per rule — why the bound renders rather than compares), DD-069 (`expected`/`found` on `Dock2MDError`), `validation/failure_taxonomy.yaml` `PDBFMT.COLUMN_MISALIGN`.

## DD-148 — [IMPLEMENTED] A truncated docking output is refused rather than half-parsed, and the wrapper stops discarding the diagnosis

**The defect.** `DockingPoseParser._parse_pose` breaks its read loop on `ENDMDL`. A file that ended before that record simply ran the loop out, and whatever atoms had been collected were returned as a complete pose — carrying the pose's full docking score with them. A file cut to two of four atoms parsed cleanly and reported −7.4 kcal/mol. A half-ligand then proceeded into reconstruction, topology generation and MD with a confident affinity attached to it, and nothing downstream had any way to notice: the atom count is not compared against anything, and the score is read from a REMARK that survives the truncation.

Found by NEG-007 (DD-147), not by reading the code. Worth stating because the read loop is short, has been reviewed, and looks correct in isolation — the bug is in what the loop does when the file *stops*, which is a state no test constructed until a negative control asked for one.

**The signal is the unclosed block, not the missing record.** The check is not "does this file contain an `ENDMDL`" but "was the MODEL block this call actually read closed by its own `ENDMDL`". The difference decides real cases: a nine-pose run truncated inside pose 9 still answers a request for pose 1 correctly, and failing that request would discard good evidence over damage that does not affect it. So `model_closed` is set only on the `ENDMDL` that ends the block being read, and the refusal fires only when the file ended while that block was still open.

**Ordering against the pre-existing empty-pose check.** A file cut immediately after its `MODEL` line satisfies both conditions. Truncation is reported first, because "pose not found" is actively misleading there — it sends the user looking for a pose that does exist in the run that produced the file, when the real answer is that the file no longer contains what was written to it.

**What is deliberately not claimed.** An unframed PDBQT — no `MODEL` record at all, the shape a *prepared ligand* file has rather than a docking *output* — carries no end-of-record marker, so truncation in one is undetectable by this mechanism and is not caught. That limitation is a test in its own right rather than a comment, so it stays a recorded decision instead of quietly becoming a regression the day someone adds framing.

**The second half of the fix, without which the first is invisible.** `parse` wrapped every exception into `FileParsingError("Unable to parse pose '<file>'.")`. That flattened the new truncation message, the pre-existing "Pose N not found", and — because `validate` runs inside the same `try` — even "File not found", into one string that names no cause and suggests no action. A diagnosis a wrapper then discards is not a diagnosis. Dock2MD's own errors now propagate unchanged and only foreign exceptions are wrapped, so a malformed coordinate column still becomes a parser error rather than escaping as a bare `ValueError`. This is the same `BEHAVIOR.UNACTIONABLE_MESSAGE` shape DD-147 recorded against the writer, in a different module.

The refusal uses `PDBQTParseError` with the `expected`/`found`/`fix_suggestion` fields DD-069 added, so it names the pose, the atom count it did read, and what to do — re-run or re-copy, with the note that an interrupted engine's last pose cannot be reconstructed from what was written.

**Verification.** NEG-007 moves from a failing control to a passing one, and is promoted into the pinned regression set in `test_negative_controls.py` — the obligation DD-147 placed on whichever entry repaired it, discharged here rather than deferred. `test_docking_pose_truncation.py` pins the refusal, the actionable-message property, the ordering against the empty-pose check, and every boundary that must still be accepted: an intact earlier pose under later truncation, complete multi-pose files at every index, unframed input, absent poses, missing files, and foreign exceptions still being wrapped. Full suite: 2,719 passed, 0 failed.

Related: DD-147 (the negative control that found this, and the promotion rule discharged here), DD-069 (`expected`/`found` on `Dock2MDError`), DD-054C (the flexible-residue handling in the same loop, untouched), `validation/failure_taxonomy.yaml` `PARSE.TRUNCATED_INPUT`.

## DD-147 — [IMPLEMENTED] Negative controls: proving what Dock2MD refuses, and the two refusals it turned out not to have

**This entry changes no Dock2MD behaviour.** It adds a harness that asks the opposite question from every other part of the validation framework — not "did a correct input produce a correct output" but "did an input that *cannot* be reconstructed correctly get refused" — and it records that two of the four controls it implements currently fail. The defects those two exposed are deliberately *not* fixed here; each gets its own entry, because a commit that both discovers a defect and repairs it destroys the baseline that demonstrates the defect existed.

**Why the refusal side needs its own machinery.** `validation/phase1/` drives a correct system through entry points and compares oracles against a reference. A refusal has no reference molecule — there is nothing to compare, only a question about whether execution stopped. So the two share the taxonomy and the report schema and nothing else. `negative/runner.py` imports `phase1/taxonomy.py` rather than reimplementing severity lookup, for the reason that module's own docstring gives: a severity table copied into a second module is a second taxonomy, free to drift from the first.

**The inversion at the centre of the design.** A correct refusal is recorded in the report's `failures` array with `expected_failure: true`. That reads like a contradiction and is not one. The array is the record of everything the run classified, and for a negative control the classified refusal *is* the evidence — it is what lets a reader see **which** refusal happened rather than only that the run passed. A genuine defect here has the opposite shape: no refusal at all, recorded with `expected_failure: false` and counted toward the blocking total. `report.schema.json` already carried this vocabulary; DD-145's addendum makes the same observation about `error`, and the same lesson applies — a schema field nothing can produce is indistinguishable from one nobody needs.

**Failing controls are evidence, not expected failures.** The tests assert schema conformance, taxonomy resolution, corpus agreement, and the two refusals that already work. They deliberately do **not** assert that NEG-007 and NEG-010 fail. Pinning a defect as expected behaviour produces a test that keeps passing after the defect is fixed and silently blocks the fix from being noticed — the failure mode already recorded against this project, where a stale test kept enforcing a superseded decision while passing. The failing controls live in the emitted reports, which is where evidence belongs; when each defect is repaired, its control is promoted into the pinned regression set by its own entry.

**What the two failures are**, in the taxonomy's terms and no further, since diagnosis belongs to the entries that will fix them. `PARSE.TRUNCATED_INPUT`: `DockingPoseParser` breaks its read loop on `ENDMDL`, so a file that ends first simply runs the loop out and returns whatever atoms it collected as a complete pose — a file cut to two of four atoms parsed cleanly and reported the full docking score. `PDBFMT.COLUMN_MISALIGN`: `writer.py` guards `math.isfinite` but not magnitude, and `%8.3f` widens rather than truncating, so a coordinate past 9999.999 shifts every subsequent column and the malformed line is written with no error at all. The second carries a `BEHAVIOR.UNACTIONABLE_MESSAGE` finding layered on it, since the eventual symptom is `Unable to parse receptor '<path>'` — a message that blames the file and never reveals Dock2MD wrote it.

**The limitation this harness cannot close by itself.** Dock2MD raises Python exceptions carrying human-readable messages, not taxonomy classes. So these cases can prove *refused* and *message actionable*, but not *refused with the right class* — when a probe reports an observed class, that is the harness mapping an exception onto the taxonomy, not Dock2MD declaring its own failure class. This is recorded in `cases.py` rather than hidden behind a mapping table that would look authoritative. Closing it means teaching Dock2MD's exception hierarchy to carry a class, which is a design decision and not a test change; `BEHAVIOR.WRONG_ERROR_CLASS` exists in the taxonomy and is currently unreachable for exactly this reason.

**Smaller choices, recorded so they are not undone.** Fixtures are generated from code rather than committed, so a reader can see precisely what makes each input invalid instead of diffing an opaque file — which is also what makes `regeneration_command: null` honest in the corpus entries, since there is no external artifact to regenerate. `negative/__init__.py` carries no re-exports, because importing `.runner` there makes `python -m negative.runner` execute the module twice and run every probe twice. A probe that crashes yields outcome `error`, never `fail`: a crashed probe observed nothing, and counting that as a refusal that did not happen would fabricate a defect.

**Scope.** Four T0 controls — NEG-007 through NEG-010 — chosen because each is reachable through the parser or the writer alone. NEG-001 through NEG-006 and NEG-011 need a real structure or a force-field pass, which puts them in T1/T2 and outside what a hosted CI run may depend on (framework §7). They stay declared in `corpus.yaml` and unimplemented here, and a test asserts the gap explicitly so that "the negative controls pass" can never be read as "every negative control ran".

Related: DD-145 (the asset schema and driver this deliberately does not extend), DD-146 (provenance multiplication — the positive-evidence counterpart), DD-132 (one owner per rule, the reason the taxonomy is imported rather than copied), `docs/VALIDATION_FRAMEWORK.md` Appendix C (the silent-failure policy these controls test) and Part V (the taxonomy), `validation/corpus.yaml` (the `expected_failure` declarations the harness executes rather than invents).

## DD-146 — [PROPOSED — DESIGN ONLY, NOT IMPLEMENTED] Provenance multiplication of 3HTB+JZ4: one molecule through seven entry points, as validation evidence rather than software behaviour

**Phase 1 provenance multiplication is a validation execution that produces schema-valid reports. It is not part of the normal CI test suite.** That sentence is first because the pull in the other direction will be constant: the machinery looks like a test, and someone will eventually try to fold it into pytest. `corpus.yaml`, `failure_taxonomy.yaml`, `system.schema.json` and `report.schema.json` exist so that validation yields persistent, citable evidence, not a pass/fail signal that vanishes with the CI job.

This is also a different *category* of decision from its neighbours, and that difference explains the shape of everything below. DD-125 corrected one backend's behaviour; DD-126 optimized one execution path. **DD-146's primary deliverable is scientific evidence, not software behaviour.** The reporting layer, the taxonomy integration and the ledger constraint are therefore first-class parts of the design rather than implementation details — the evidence is the product, and the code exists to generate it.

**Why this system and this phase.** `docs/VALIDATION_FRAMEWORK.md` Part VIII ranks its roadmap by expected defect yield per unit effort and names one item outright: *"If only one thing is done: Phase 1's provenance multiplication of 3HTB+JZ4."* One system whose chemistry is completely known, driven through every entry point, makes any chemical divergence between branches a defect **by construction** — no external reference, no curation, no judgement. It needs no acquisition and no MD, and it targets the exact code region that produced the DD-104–DD-110 ligand-detection cluster and DD-125's coordinate defect. 3HTB is the least scientifically interesting system in the corpus and the most operationally valuable, precisely because it is cheap enough to re-enter seven times.

### Scope

Included: **EP-1 through EP-7**, matching §10's multiplication diagram exactly — Dock2MD docks (EP-1), co-crystal extraction in place (EP-2), externally generated docking output (EP-3), generic pre-made complex (EP-4), CHARMM-GUI export directory (EP-5), apo receptor with no ligand (EP-6), and batch/multi-ligand (EP-7). Every one of these already has its assets: 3HTB *is* the co-crystal, VAL-001 is its apo form, and VAL-007 is its CHARMM-GUI export.

**EP-3 is defined by provenance, not by engine.** It validates externally generated docking output. Phase 1 covers the subset generable locally (Vina, Smina, AutoDock4, rDock); engines requiring donated fixtures (Glide, GOLD, PyRx) are Phase 2's W7–W12 and are not a gap in this entry. Stating it this way keeps the scope stable as the engine roster changes.

Deferred, each with a reason rather than by omission: **EP-8** (AlphaFold receptor) needs a T4-lysozyme model that does not exist in the corpus and belongs to VAL-014; §10's own diagram omits it. **EP-9** (resume) is a pathway-level check assigned to Phase 2 as W20.

### Validation oracles

There is not one oracle here but three, and conflating them is the failure mode this section exists to prevent. Reports name the oracle that failed — `O2 failed`, not `oracle failed`.

**O1 — Chemistry oracle.** Isomeric canonical SMILES with hydrogens stripped, net formal charge, heavy-atom count, explicit-hydrogen count, element composition, bond orders, and stereocentre assignment. Applies to every ligand-bearing branch: EP-1, EP-2, EP-3, EP-4, EP-5, EP-7. Zero tolerance — the molecule is identical by construction.

**O2 — Coordinate oracle.** JZ4 heavy-atom RMSD against the deposited crystal pose, symmetry-corrected, within the project's coordinate-equivalence tolerance (defined once in Verification below). Applies **only** to pose-preserving branches: EP-2, EP-4, EP-5.

> **Pose-preserving versus pose-generating is a scope boundary, not a tolerance.**
> EP-1 and EP-3 *generate* a pose; they are exempt from O2 by construction, never by convenience. Comparing a docked pose against a crystal pose and calling disagreement a failure would silently convert this evidence run into a docking-accuracy benchmark — precisely the scope the framework declines in Part VII. Docking accuracy is `validate-docking`'s question (DD-097), asked elsewhere, against different criteria.

**O3 — Receptor topology oracle.** Residue count and sequence, chain identifiers, and post-preparation heavy-atom count. Applies to all seven branches **including EP-6**, which carries no ligand and therefore participates in O3 alone. That is a structural property of the test, not an exception.

Not compared by any oracle: timestamps, file paths, workspace names, run identifiers, engine version strings.

*The motivating example, and the smallest possible proof that O1 is correctly defined.* JZ4 read from its crystal SDF normalizes to `CCCc1ccccc1O`, formal charge 0, 10 heavy atoms, 12 explicit hydrogens, `{SINGLE: 4, AROMATIC: 6}`, no stereocentres. The same molecule reconstructed through an entirely different route — canonical SMILES round-trip, a different file format and a different code path — produces a byte-identical O1 record: divergence `()`. That is what the chemistry oracle asserts and why it compares *normalized molecular identity* rather than file bytes or raw structures. Two independent reconstruction paths converging on one record is the whole mechanism of provenance multiplication, demonstrated on a single molecule before any entry point is involved.

**Comparison is canonical, not pairwise.** Each branch normalizes into a canonical record and is compared against a single canonical reference per oracle — `O(N)` comparisons, not `O(N²)`. Seven branches would need 21 pairwise comparisons, nine would need 36, and the count grows quadratically for no gain: agreement with a canonical reference is transitive, so "every branch agrees with every other" follows without ever computing it. For O1 the reference is the normalized chemistry record; for O2, the deposited crystal pose; for O3, the canonical receptor topology record.

### Invariants

* **P-1** Chemistry is entry-point-independent: O1's record is identical across every ligand-bearing branch.
* **P-2** Pose-preserving branches preserve the pose within the coordinate-equivalence tolerance; pose-generating branches are outside O2 entirely.
* **P-3** Receptor topology is entry-point-independent, including the apo branch.
* **P-4** The reference is derived from **invariant molecular properties, not stored golden files.** A golden SDF would encode one moment's output as correctness, so an improvement to preparation would present as a failure and the fixture would be updated to match — validating nothing. Deriving the reference from properties that cannot legitimately change makes the check immune to that decay.
* **P-5** Every detected divergence maps to a class in `failure_taxonomy.yaml`. An unmappable divergence is a **taxonomy defect**, reported as one, never silently filed as "other".
* **P-6** Every provenance-multiplication execution produces one schema-valid report suitable for inclusion in validation evidence.
* **P-7** Every branch records transformation detail sufficient to explain a detected divergence, in a form the Transformation Ledger (§6) can later absorb — see the dependency note below.

### Verification

**Coordinate-equivalence tolerance is defined once, here: 0.1 Å** heavy-atom RMSD, symmetry-corrected. It absorbs PDB-to-SDF round-trip precision, nothing more. It is deliberately not written into P-2, so revising it never edits an invariant.

Reused rather than rebuilt: `LigandPreparer`/`PreparedLigand` for canonical SMILES and formal charge; `identify_receptor_bound_ligand` and `detect_ligand_residue` (DD-107/DD-108); `prepare-complex`'s `AssignBondOrdersFromTemplate` chemistry restoration (DD-104); `validate-docking`'s symmetry-corrected RMSD (DD-097); `ComplexWriter`. Per Part VIII, adopt `spyrmsd` rather than reimplementing symmetry correction — first confirming whether `validate-docking` already depends on it.

Genuinely new: a branch driver that runs one corpus system through N entry points and collects a comparable record from each; the canonical-reference comparator for the three oracles; and the taxonomy mapping layer.

**Dependency, stated rather than assumed: the Transformation Ledger does not exist yet.** Part VIII assigns it to Phase 0, but no implementation is present (`md_ledger.py` is DD-067's unrelated MD stage-transition record). Building it is a cross-cutting architectural change touching every pipeline stage and deserves its own decision; folding it in here would violate the minimum-abstraction rule and make an evidence run hostage to an infrastructure project. DD-146 therefore proceeds **without** it, and the consequence is stated plainly: the oracles detect *that* a divergence exists and *between which branches*, but attributing it to a specific transformation stage remains manual until the ledger lands. P-7 keeps the per-branch records ledger-shaped so that attribution becomes automatic later without re-designing this work. If Phase 1 finds several divergences whose stage attribution is expensive, that is itself the strongest available argument for building the ledger next.

### Failure mapping

Divergence classes are mapped to `failure_taxonomy.yaml` **before** implementation, so a real finding is classified rather than described. Predicted classes, from where defects have actually clustered: ligand identity and detection (the DD-104–DD-110 cluster), coordinate-frame errors (DD-125's class), bond-order and aromaticity loss across PDB round-trips (DD-103's territory), and charge-provenance mismatch (the open EV-LIMIT-046). Where a real divergence has no class, the taxonomy gains one — a Phase 1 deliverable, not an obstacle.

### Exit criteria

All seven branches execute and emit schema-valid reports; every O1 and O3 comparison and every in-scope O2 comparison either **passes or results in a documented Design Decision**; every divergence is taxonomy-classified; the run is reproducible from `corpus.yaml` with no hand-editing; and it completes without a `slow` marking, since it involves no MD and no acquisition.

**Finding defects is a success mode, not a failure of the run.** A divergence that produces a DD has done exactly what provenance multiplication is for; a divergence that is observed and not filed is the only real failure. Zero defects is explicitly *not* an exit criterion — an evidence run that can only succeed by finding nothing would be evidence of nothing.

### Preconditions

**VAL-002's assets must be declared in `corpus.yaml` before provenance multiplication can execute.** This is a genuine dependency, not an implementation delay: DD-146's exit criteria require the run be reproducible from `corpus.yaml` with no hand-editing, and a driver that accepts explicit file paths would quietly make that unreachable. There is deliberately **no explicit-path API** — `run_phase1(receptor_path, ligand_path, ...)` alongside `run_phase1(corpus_entry)` would be two competing entry points for one operation, and the temporary one becomes permanent. The driver can only execute from a corpus entry.

Assets are declared **by role, not by filename** — `crystal_receptor`, `crystal_ligand`, `prepared_complex`, `charmm_gui_export`, `docking_output`. EP-2 asks the corpus for `crystal_ligand`, never for `JZ4.sdf`. Roles survive directory reorganization; filenames do not, and a validation run whose reproducibility depends on a path is reproducible only until someone tidies a folder.

Two blocking sub-dependencies, both outside this entry's authority:

1. *`system.schema.json` does not currently permit an asset inventory.* Both the entry root and the `provenance` object are `additionalProperties: false`, and no `assets` key is declared. Declaring assets therefore requires an additive schema extension, which binds every future corpus entry and belongs to whoever owns the validation-framework contract — not to this entry. The request is one change, stated concretely: an **optional** root-level `assets` object, keyed by an **enum** of roles (`crystal_receptor`, `crystal_ligand`, `prepared_receptor`, `prepared_complex`, `charmm_gui_export`, `external_docking_output`, `apo_receptor`), each value a structured object carrying `path`, `sha256`, `required`, and its own `source`/`identifier`. Optional at the root so no existing entry breaks. An enum rather than free-form keys so a typo becomes a schema error instead of a silent "asset missing" — the same fail-loudly posture the rest of the framework takes. A structured object rather than a bare path string so later entries can legitimately omit a role (`required: false`) and so future metadata (format, `generated_by`, checksum algorithm) has somewhere to live without a second schema change. Per-asset `source`/`identifier` duplicates `provenance` slightly and is worth it: the question asked six months from now is "why is this file here?", and the answer should already be in the corpus rather than reconstructed from a commit message.
2. *The candidate asset files' ownership is unconfirmed.* Files matching every branch's inputs currently sit untracked at the repository root. They are not moved, copied, or referenced here until their ownership is established; populating `validation/assets/` should be a dedicated commit whose only purpose is that.

### Implementation shape

Lives under `validation/phase1/`, **not** `tests/`. CI verifies that the validation machinery works; it does not regenerate evidence. The layout follows the data flow: a branch driver, per-domain comparators, one taxonomy module, one report builder.

Every entry point returns the *same* structure — `BranchResult`, carrying normalized chemistry, normalized topology, normalized pose, and the transformation records of P-7. Normalization happens immediately, at the branch boundary: everything downstream operates on normalized records, so no comparison step ever touches an SDF or a PDB. File format is a property of the entry point, not of the comparison.

Comparison is a **canonical comparison engine**, not a pairwise one. EP-2 supplies the canonical reference, because it is the deposited co-crystal — the one branch whose chemistry and pose are ground truth rather than derived. Every other branch is compared against it: seven comparisons, not twenty-one, and the count stays linear as entry points are added.

Each domain gets its own comparator (`compare_chemistry`, `compare_topology`, `compare_coordinates`, `compare_metadata`), each returning a uniform result — never one large `compare()`. **Taxonomy classification lives in exactly one module**; a threshold-to-class decision written inline at each comparison site would duplicate the taxonomy across the codebase and let the copies drift. Results accumulate in a report builder that owns serialization; no comparator writes JSON.

Built in seven independently committable stages, each leaving a usable intermediate capability: branch driver returning seven normalized results; then chemistry comparison; then topology; then coordinates; then taxonomy mapping; then schema-valid report output; then the VAL-002 report itself, at which point Phase 1 exists.

Related: `docs/VALIDATION_FRAMEWORK.md` §6 (the Transformation Ledger this defers to), §10 (provenance multiplication), §13 (minimal publication corpus), Part VII (the benchmark declines that fix this scope), Part VIII (the roadmap this executes); DD-097 (symmetry-corrected RMSD, and the docking-accuracy question kept separate from O2); DD-104/DD-107/DD-108 (the detection machinery reused, and the defect cluster targeted); DD-125 (the coordinate-frame defect class O2 exists to catch); DD-102 (generic complex input, EP-4).

## DD-130 — [PARTIALLY IMPLEMENTED — Rule 1 done, Rule 2 deferred] Configuration completeness: a workflow file cannot currently specify a reproducible run

**Status: PROPOSED, 2026-08-02. Design investigation only — no implementation, no schema change.** Motivated by `docs/INTERFACE_CONSISTENCY_AUDIT_2026Q3.md` finding R1. Opened separately from DD-127/DD-128 because this is not a discoverability gap or a missing capability; it is a contradiction between two positions the project already holds.

**The contradiction, stated from the project's own source.** `workflow_config.py:2065-2083` builds the run manifest's `effective_configuration` block. It contains `embedding_seed`, added by DD-062B with this reasoning, verbatim in the source:

> `# DD-062B: reproducibility-relevant -- ETKDG conformer embedding is stochastic without a fixed seed`

Meanwhile `workflow_config.py:1644` states, equally plainly:

> `# DD-051 §2: n_conformers has no YAML representation`

and `embedding_seed` likewise has none. So the project asserts simultaneously that the embedding seed is part of the experimental record, and that it cannot be written into the file users are directed to version-control. `workflow_property_ranking.yaml`'s own header describes its contents as "scientific policy … exactly the kind of thing worth version-controlling and reusing across many runs." A user who commits their workflow YAML has not committed their experiment.

Neither prior decision was wrong. DD-051 §2 scoped `n_conformers` out of the YAML when the YAML was young; DD-062B later recognised the seed as reproducibility-relevant and surfaced it in the manifest. No decision has ever considered the two together, which is exactly the gap this entry exists to close.

**The rule proposed, and why it is procedural.**

> If a parameter is recorded in the run manifest for reproducibility, the project must explicitly justify why it is or is not expressible in the workflow configuration.

This deliberately does **not** say "everything reproducibility-relevant belongs in YAML." It forces no particular outcome for any parameter. What it requires is that every manifest-recorded parameter carries a conscious architectural decision rather than an inherited accident, which converts silent drift into a reviewable list. It can therefore be adopted before there is agreement on any individual case — a substantive rule would have to be re-litigated parameter by parameter.

The underlying distinction the rule serves: **persistent scientific policy belongs in the workflow configuration; ephemeral execution context belongs on the command line.** Input filename, output directory, verbosity, overwrite and logging are ephemeral by any reading. Conformer count, random seed, protonation policy and force field are not.

**Reason from `embedding_seed`, not from `n_conformers`.** `n_conformers` is defensible as per-run performance tuning, so opening with it invites an argument about that one parameter and settles nothing. A random seed exists for no purpose other than making a run repeatable, so "ephemeral execution context" is not an available counter-argument for it. Establish the rule on the case that cannot be disputed, then apply it to the contestable ones.

**Scope of the classification, once the rule is accepted.** Every entry in `effective_configuration`, plus the CLI-only capabilities the audit lists: `n_conformers`, `allow_salts`, `optimize_existing_3d`, `include_hetatm`, `id_column`, `smiles_column`, `sheet`, `keep_prepared_inputs`, and run-path `top_n`/`top_percent`. Each gets a classification and a recorded justification, populating Part B of the audit — which is deliberately empty precisely so that judgments never sit in a table of observations.

**Open questions this entry does not settle.**

1. *Does the rule apply in reverse?* A YAML key absent from `effective_configuration` is the mirror-image gap: settable but unrecorded, so a manifest would not reproduce it. Whether that is equally a defect needs deciding.
2. *Input binding.* `id_column`/`smiles_column`/`sheet` may legitimately be CLI-only under the ephemeral/persistent rule, on the argument that YAML describes the experiment while the CLI describes today's input file. `include_hetatm` is likely different in kind — it changes which atoms count as part of the structure, which is biological interpretation, not file parsing.
3. *CLI-vs-YAML precedence* for any newly-added key, which must follow the existing CLI > YAML > default convention rather than inventing a second one.
4. *Whether adding these keys is a `schema_version` bump.* Purely additive keys have not required one before; this entry does not assume that changes.

**Explicitly not in scope.** Implementing any key. Renaming anything. The `keep_complexes` path-versus-boolean convention split (audit R4) — related, but a naming decision rather than a completeness one.

**A note on sequencing.** This entry should be settled before DD-128's autobox modes and before any `poses_per_compound` work, because both will otherwise add configuration surface under the same unexamined boundary that produced R1. It does **not** depend on the DD-126 regression work; that is implementation, this is architecture — though whoever touches ligand preparation next will already be in the code any `embedding_seed` plumbing would land in.

Related: DD-051 §2 (scoped `n_conformers` out of the YAML), DD-062B (added `embedding_seed` to the manifest as reproducibility-relevant — the other half of the contradiction), DD-127 (the vocabulary/discoverability work this follows), DD-128 (autobox modes, which should wait on this), `docs/INTERFACE_CONSISTENCY_AUDIT_2026Q3.md` (finding R1, and Part B which this entry would populate).

### DD-130 addendum — classification pass result (2026-08-02)

The classification pass called for above has been run; `docs/INTERFACE_CONSISTENCY_AUDIT_2026Q3.md` Part B is now populated. Two results change this entry's own premises and are recorded here rather than silently absorbed.

**R1 was overstated, and is corrected.** `embedding_seed` defaults to a fixed value (`utils.py:1011`, `= 42`), so runs are deterministic unless deliberately overridden, and the seed is manifest-recorded either way. The accurate claim is narrower than "a workflow file cannot specify a reproducible run": a *non-default* seed cannot be stored in the workflow. The contradiction between DD-051 §2 and DD-062B stands exactly as described; its consequences are smaller than first stated. The correction is recorded rather than edited away, since the overstatement is what motivated opening the entry.

**A worse class was found, which the original framing missed entirely.** Three parameters are CLI-only *and* absent from `effective_configuration` — `allow_salts` (keeps only the largest fragment of a multi-fragment input, determining which chemical entity is docked), `optimize_existing_3d` (re-optimizes an already-valid conformer instead of preserving it, determining the docked geometry), and `include_hetatm` (retains waters/metals/cofactors, and is required for PLIP to detect `water_bridge`/`metal_complex`, determining which interactions can be found).

Each materially changes the scientific result. Neither the workflow file nor the manifest records the choice, so two runs differing in any of them produce different science and leave no artifact distinguishing them. Class 1 (`n_conformers`, `embedding_seed`) is at least self-describing after the fact; Class 2 is not recorded anywhere.

**Consequently this entry's proposed rule is necessary but not sufficient.** As written it is conditioned on manifest presence, so it catches Class 1 precisely and is blind to Class 2 — whose defining property is manifest absence. A complementary test is required, and logically precedes it:

> If a parameter can change the scientific result of a run, it must appear in the run manifest. Whether it also belongs in the workflow configuration is then decided by the manifest rule above.

The second test makes the manifest a complete record of what was done; the first governs what can be specified in advance. Neither alone closes the loop, and the ordering matters — a parameter must be recorded before there is anything for the manifest rule to act on.

**Revised scope.** Class 2 (`allow_salts`, `optimize_existing_3d`, `include_hetatm`) is now the higher priority, ahead of Class 1, on the grounds that an unrecorded scientific choice is worse than an unspecifiable one. `keep_prepared_inputs` is classified as ephemeral execution context and needs no change. `top_n`/`top_percent` and the input-binding keys (`id_column`/`smiles_column`/`sheet`) remain deliberately unresolved.

Still design-only: no implementation, no schema change, no manifest change.

### DD-130 status — Rule 1 implemented (2026-08-03)

**Rule 1 (manifest completeness) is implemented and committed (`030bff0`). Rule 2 (workflow expressibility) remains deferred, deliberately.**

Implemented. Five result-affecting parameters are now recorded in the manifest's `effective_configuration`: `allow_salts`, `optimize_existing_3d`, `include_hetatm`, `ligand_reference` and `validate`. The last two were not among the three originally named — `ligand_reference` supplies bond order/aromaticity/stereochemistry and therefore drives interaction typing, so identical poses report different interactions depending on it; `validate` gates which reconstructed complexes survive to be analyzed at all. Defaults are recorded explicitly rather than omitted, so a reader can distinguish "defaulted" from "this version did not record it".

Every other `RunConfig` field was audited rather than only the named three. The docking box was already covered (`box_center`/`box_size`/`box_provenance` on `RunStageDetail`). Scheduling parameters (`workers`, `resume`, `prepare_batch_size`) are not result-affecting — DD-126 established that batching is byte-identical. Input-binding keys (`id_column`/`smiles_column`/`sheet`) remain deliberately unresolved.

A real defect was found and fixed in the same change, because the manifest work could not be correct without it. None of these parameters were consumed from `cli_overrides`, so under `--config` the flags were accepted by argparse and then silently discarded: `run --config wf.yaml --include-hetatm` produced a run with no water or metal atoms and no warning. `--embedding-seed` was dropped identically. Recording the parameter without fixing the drop would have been worse than not recording it — the manifest would have asserted `include_hetatm: false` for a run the user explicitly asked to include them in, which is a confidently false reproducibility claim rather than a merely absent one. Eight regression tests cover both the recording and the forwarding, two of them exercised through the real CLI because a loader-level test with hand-built overrides passes either way and would not have caught the defect.

Explicitly outside this DD, and unchanged. `effective_configuration` is built only on the YAML path, and the run manifest is written only when a workflow object exists (`cli.py` constructs `RunEngine` with `workflow=None` for a pure-flag invocation), so a run driven entirely from CLI flags writes no manifest at all. Every run that writes reproducibility metadata is now complete; whether a flags-only run should write metadata is a separate architectural question and is not decided here.

Deferred to Rule 2, unchanged. Whether any of these parameters should also become workflow YAML keys; the configuration-completeness policy for the interface as a whole; and the interface-consistency decisions in `docs/INTERFACE_CONSISTENCY_AUDIT_2026Q3.md`. Rule 2 touches the public configuration API, backward compatibility, the shipped templates, documentation and discoverability, so it warrants its own review rather than being folded into what is fundamentally a reproducibility fix.

### DD-128 status — `autobox_residues` implemented (2026-08-03)

**Mode A (`autobox_residues`) is implemented and committed (`d36400b`). Mode B (`autobox_complex`) remains deferred, unimplemented and unchanged.**

Implemented, as `docking.box.autobox_residues` — a fourth mutually exclusive box mode alongside explicit `center`/`size`, `autobox_ligand` and `autobox_receptor`, exposed in `workflow_advanced.yaml` rather than left discoverable only from this entry (DD-127 established that a capability absent from every template is effectively missing; this feature was itself proposed by reviewers who could not see the autobox modes that already existed).

The design premise held: no new box mathematics was needed. `reference_box.compute_residue_autobox` selects atoms and delegates to the existing `_box_from_coordinates`, so the extrema-plus-padding construction is shared with every other autobox mode rather than duplicated. The centroid construction proposed during review is not merely suboptimal but unnecessary, and a test now asserts the property it would violate — that every named residue lies inside the resulting box — rather than asserting the formula, so a future regression reintroducing a centroid fails on the thing that actually matters.

Resolutions of the open questions this entry recorded:

1. *Chain qualification* — required. Chain-qualified selectors only, in either `CHAIN:RESNUM` (`A:41`) or `CHAIN:RESNAMENUM` (`A:HIS41`) form, the latter additionally verifying the name against the receptor and reporting what was found instead.
2. *Bare residue numbers* — **rejected**, reversing the "accept when unique" option this entry had floated. A bare number carries no self-check: unlike a residue name, a mistyped number almost always still resolves to some real residue, so the mistake surfaces as a silently misplaced box rather than as a failure. Strictness here is cheap; a silently wrong search space is not.
3. *Atom selection* — protein heavy atoms only, deliberately diverging from the reference-ligand mode, which includes hydrogens to match real Smina/Meeko `--autobox_ligand` output. There is no external tool to match here, and receptor hydrogens depend on whatever protonation the structure carries, so counting them would make the box a function of preparation history rather than of the residues named. `reference_box.py`'s module docstring, which asserted "ALL atoms" unconditionally, is corrected.
4. *Insertion codes and alternate locations* — not yet exercised; no third convention was introduced, and the existing project-wide policy still applies.
5. *Sanity bound on extent* — **not implemented.** Residues spread across distant subsites still produce a large but arithmetically correct box. Left open deliberately rather than guessed at, since any threshold would be arbitrary without evidence about real failure cases.
6. *Non-protein residues* — selectable, since selection is by chain and number rather than by residue class. Not specifically validated.

Provenance closes the loop the mode exists for. `BoxProvenance` gains a `residues` field recording the selectors a box was derived from, so the manifest can answer "why was the box here?" with the residue specification rather than only with coordinates — the same principle as DD-130 Rule 1, applied to box construction.

Deferred, unchanged. `autobox_complex` (Mode B) is not implemented. Its open questions — ligand identification, multiple candidates, the disambiguation key's form, HETATM filtering, and its relationship to `autobox_receptor`, which it would partly duplicate — are genuinely separate from residue selection and are not answered by anything above.

### DD-128A — chainless residue names resolve, following the shared resolver (2026-08-03)

**Follow-up correction to DD-128, implemented. Not a new decision — DD-128 shipped a rule that contradicted its own stated rationale.**

DD-128 required every `autobox_residues` selector to carry a chain, justified by the argument that a bare residue number has no self-check: a mistyped number still resolves to some real residue, so the mistake surfaces as a silently misplaced search space rather than an error. That argument is correct, and it is an argument about *numbers*. It does not apply to a residue *name*, which does carry the check — and `flexible_docking` had accepted chainless `ARG132` on precisely that reasoning since DD-050 §5.

The result was two different chainless-residue policies in one template, reported during review as an inconsistency. It was: the stricter rule was stricter than the reasoning behind it.

Now: `autobox_residues` resolves through `_resolve_residue_key`, the same resolver `flexible_docking`, `eligibility` and `important_residues` already use, so there is one policy rather than two that can drift. `HIS41` resolves when it matches exactly one receptor residue and fails naming every matching chain when it does not. A bare `41` is still rejected, unchanged. `A:41` — a chain-qualified number, unambiguous by construction and the form binding-site residues are usually quoted in — passes through untouched, and is the one form the shared grammar does not itself accept.

Resolution happens at the config boundary, where the receptor residue index already exists and where every other residue selector is already resolved, so `reference_box.compute_residue_autobox` sees only chain-qualified tokens and carries no resolution logic of its own.

Tests: seven added, including that a resolved chainless selector produces a box identical to its explicit form (resolution must be a pure rewrite, never a different search space), and that the same selector is treated identically by `autobox_residues` and `flexible_docking` — the defect itself, pinned.

## DD-131 — [IMPLEMENTED] Output retention is a feature toggle, not a path configuration

**Status: PROPOSED, 2026-08-03. Design only; no code changed.** Written to be implementable without reopening the design discussion.

### Background

`run` exposes two retention options, both typed as optional output paths:

```yaml
output:
  # [OFF] keep_complexes: output/complexes
  # [OFF] keep_raw_docking_output: output/raw_docking
```

They were exposed through the YAML at DD-052C, mirroring the CLI flags (`--keep-complexes DIR`) that already existed. The shape was inherited from the CLI rather than chosen.

### Problem

The user decision here is binary — *do I want to keep the reconstructed complexes?* — but the API asks a different question, *where shall I put them?*, and requires answering the second to express the first. Three consequences follow.

The options cannot be toggled the way every other optional feature in the file is. `property_filter`, `score_gate`, `ranking`, `flexible_docking` and the requirement sections all use `enabled: true/false`; these two require deleting a comment marker and supplying a value. A user scanning for "what can I turn on" sees a different mechanism for the same kind of choice.

Every shipped template answers the "where" question identically (`output/complexes`, `output/raw_docking`), which is evidence the path was never the interesting part. The template is supplying a default dressed as a decision.

And the same key has two shapes across two commands: `RunConfig.keep_complexes` is `Optional[Path]`, `ScreenConfig.keep_complexes` is `bool` (`utils.py:1016` vs `:831`). Knowledge does not transfer between `run` and `screen`. This is finding **R4/I1** of `docs/INTERFACE_CONSISTENCY_AUDIT_2026Q3.md`.

### Existing architecture — the reason this entry is small

The wanted architecture already exists in the codebase and must be reused, not re-invented. `screen_engine.py:289` converts a boolean into a concrete path **at the boundary**, then hands the downstream config a real `Path`:

```python
keep_complexes=(
    self.config.output_directory / "complexes"
    if self.config.keep_complexes else None
),
```

`ScreenConfig`'s own docstring gives the rationale: fixing the location to a predictable subdirectory keeps "the whole run's output self-contained under one directory" rather than accepting an arbitrary user path.

The consequence is decisive for scope: **the internal representation does not change.** `RunConfig.keep_complexes` stays `Optional[Path]`, every consumer downstream (`run_engine.py:540-541`, `_retention_subdir`, the preservation calls) is untouched, and only the input layer learns a second accepted form.

### Design

*Public API.* Both keys accept a boolean or an explicit path:

```yaml
output:
  keep_complexes: false
  keep_raw_docking_output: false
```

*Derivation.* `true` resolves to a subdirectory of the results location. `run` has no `output_directory` — that field belongs to `ScreenConfig` — so the base is `csv_output.parent`:

| Key | `true` resolves to |
|---|---|
| `keep_complexes` | `csv_output.parent / "complexes"` |
| `keep_raw_docking_output` | `csv_output.parent / "raw_docking"` |

For every shipped template `csv_output` is `output/interactions.csv`, so these resolve to `output/complexes` and `output/raw_docking` — precisely the paths the templates document today. **The boolean form reproducing the existing documented default is the strongest evidence the derivation rule is the right one**; it was chosen to match observed behaviour, not invented.

*Internal representation.* Unchanged: `Optional[Path]`, `None` meaning "do not retain". `false` and an absent key are indistinguishable downstream, exactly as today.

*Conversion site.* Exactly one, in the config layer where the value is resolved. The rule must not be implemented a second time in the CLI, in `RunEngine`, or in the manifest writer — that is the second-source-of-truth hazard DD-132 exists to remove, and this entry must not add a fourth instance of it.

### Alternatives considered

*Replace the path form outright.* Rejected: it breaks every existing workflow file and CLI invocation that names a directory, for no gain — a user who genuinely wants a specific location has a legitimate need.

*A separate `keep_complexes_dir` key alongside a boolean.* Rejected: two keys for one concept, which is the disease rather than the cure, and it creates a new invalid state (`keep_complexes: false` with a directory set).

*Change `RunConfig` to `bool` and derive inside `RunEngine`.* Rejected: it changes a field type consumed in several places, discards the ability to name a path, and moves resolution away from the config boundary where every other resolution already happens.

*Give `run` an `output_directory` mirroring `ScreenConfig`.* Rejected as out of scope. It is a larger and separately arguable change — `run`'s outputs are individually-named files, not a directory — and this entry does not need it.

### Backward compatibility

Total. `keep_complexes: output/complexes` continues to mean exactly what it means today; `--keep-complexes DIR` is unchanged. The boolean is an additional accepted form, not a replacement. No `schema_version` bump: the change is purely additive at the input layer, consistent with how other purely-additive keys have been treated.

### CLI

`--keep-complexes` and `--keep-raw-docking-output` gain a bare form meaning "retain, derive the location", while continuing to accept an explicit directory. `argparse`'s `nargs="?"` with `const=True` expresses this directly. The existing interface is not removed.

Precedence follows the project's existing rule unchanged: CLI beats YAML beats default.

### Manifest

The manifest records the **resolved directory**, whichever form requested it — it records what happened, not how it was asked for. This likely requires no new work: `RunConfig` already carries resolved `Optional[Path]` values, so resolving at the boundary carries through to whatever already reports them. That expectation must be **verified rather than assumed** during implementation.

### Templates

Every shipped template uses the boolean form only:

```yaml
output:
  keep_complexes: false             # save every reconstructed complex
  keep_raw_docking_output: false    # save each engine's raw output
```

No commented path examples remain. The derived-directory rule belongs in `docs/USAGE.md`, not in template comments: a template comment should say what the option does, and a user who needs to know where the files land can be told once in the reference.

Note the side effect, which is desirable: these two options stop being `[OFF]` blocks and become ordinary toggles, so they gain the `enabled:`-style uniformity the rest of the file already has.

### Validation

`false` and absent are equivalent. A path is validated exactly as today. The one genuinely new failure mode is a boolean `true` when `csv_output` is unset or not a real path — impossible through the YAML loader (`interactions_csv` is required) but reachable if `RunConfig` is constructed directly, so the derivation must fail loudly rather than produce a path rooted at the working directory.

### Tests

1. `keep_complexes: true` derives `<csv_output parent>/complexes`.
2. `keep_raw_docking_output: true` derives `<csv_output parent>/raw_docking`.
3. Explicit path form is honoured unchanged.
4. `false` and an absent key both yield `None`.
5. CLI bare flag derives; CLI explicit path is honoured.
6. CLI beats YAML for both forms.
7. The manifest records the resolved directory for both forms.
8. Every shipped template still loads, and none contains a commented retention path.
9. A document mixing forms (one boolean, one explicit path) resolves each independently.

### Invariants this establishes

**A user-facing option that expresses a binary choice must be spelled as a boolean, even when the implementation needs a value.** Supplying the value is the system's job when a sensible one exists.

**Derivation happens once, at the config boundary.** No downstream consumer may re-derive a retention location.

### Future extensibility

`keep_prepared_inputs` is CLI-only today (`workflow_config.py:1654`, an explicit prior scope decision) and is the obvious third member of this family; it should adopt the same shape when it gains a YAML form. Should `run` ever acquire a real `output_directory`, the derivation base changes in one place and nothing else moves — which is itself an argument for resolving at the boundary rather than at the point of use.

Related: DD-052C (which exposed these keys in YAML in their current shape), DD-127 (the `enabled:`-toggle uniformity this brings them into line with), DD-130 (manifest-completeness reasoning), DD-132 (validation consolidation — this entry must not add a duplicate conversion site), `docs/INTERFACE_CONSISTENCY_AUDIT_2026Q3.md` finding R4/I1.

### DD-131 status — implemented (2026-08-03)

Shipped in `e15569e` (YAML surface) and `42dec52` (CLI). Nothing deferred. Both entry points delegate to one `_resolve_retention`; `RunConfig` field types are unchanged; `true` derives `<interactions_csv parent>/complexes` and `.../raw_docking`, reproducing the paths the templates already documented.

Two things the implementation revealed that the design did not anticipate. The CLI half was not merely an argparse change: the non-`--config` path constructs `RunConfig` directly, bypassing the loader's conversion boundary, so a bare `True` reached `Path(True)` and raised — it needed conversion at that second boundary, delegating rather than re-deriving. And `_resolve_retention` originally raised on `None`, invisible while the YAML caller (which guards before calling) was its only caller; latent defects in a helper surface when a second caller appears, so it is now total over `None`/`False`/`True`/`Path`.

## DD-132 — [IMPLEMENTED] A single semantic owner for validation rules checked at more than one layer

**Status: IMPLEMENTED, 2026-08-03** (`deefc69` part 1, `0840f9e` part 2).

**Problem.** Dock2MD validates the same value at two layers by design — the YAML parser rejects bad input with a user-facing message and a dotted path, and the runtime dataclasses reject it again so a config built in Python cannot skip the check. That layering is correct. What was wrong was each layer writing the RULE itself: `workers > 0` existed independently in `utils.py` and `workflow_config.py` with two different messages, `top_n > 0` in `utils.py` and `score_selection.py`, and box-mode exclusivity in three places. Nothing kept any of them in step. This is audit finding I4, and DD-128 is how it was noticed — adding a fourth box mode required editing two sites, and the author (this project) duly edited both rather than consolidating.

**The invariant established.**

> Every validation rule has exactly one semantic owner. Other layers may delegate to it, but may not independently reimplement it.

Stronger than "do not duplicate validation": it permits parser→helper and dataclass→helper, and forbids parser and dataclass each writing `if x < 1`. That second shape is how I4 appeared — two harmless-looking lines that then drifted.

**Design.** `src/dock2md/validation.py` owns the rules and is a verified leaf module (imports nothing from the package; imported by `score_selection.py`, `utils.py`, `workflow_config.py` — pure fan-in, no cycle). Each layer keeps what is genuinely local: terminology and aliases, error type, input representation, and what "given" means. Only the rule is shared. Helpers raise `ValueError`; the parser translates to `WorkflowConfigError` at its own boundary, so user-facing framing stays with the layer that owns presentation.

**Two findings that changed the implementation.**

*The two `top_n` sites were not the same rule.* They carried byte-identical messages but opposite treatment of `None` — `score_selection` required a value, `RunConfig` treated `None` as "not requested". Collapsing them onto one default would have silently changed a caller's behaviour while claiming to remove duplication. `allow_none` is therefore an explicit axis. Naive consolidation can be worse than duplication.

*Box exclusivity had three implementations, not two.* The message-based audit found the RunConfig and YAML-box sites. A third lived in the CLI-box branch and phrased the same rule differently ("Conflicting box definitions on the CLI"), so no phrasing search could reach it. It was caught by a source-level guard test firing on a leftover reference during implementation.

**The generalizable lesson, and the reason this entry records method rather than only outcome:** *searching by error message finds duplicated TEXT, not duplicated SEMANTICS.* Copy-pasted duplicates are findable by text; independently-written ones are not, and they are the more dangerous kind because nothing suggests they are related. A future duplication audit should run in three passes: identical messages, then identical conditions, then source-level guards for independent implementations.

**Box modes are now defined exactly once.** `BOX_MODE_NAMES` declares which modes exist; `validate_exclusive_box_modes` enforces "at most one". Adding a fifth (`autobox_complex` is queued) is one edit to that tuple. Unknown modes are rejected rather than ignored, so passing `autobox_complex` before declaring it fails loudly instead of being silently omitted from the check — precisely the failure the function exists to prevent.

**Deliberately not done.** Fifteen inline non-empty-string checks remain across `workflow_config.py`, `md_workflow_config.py` and `solvation.py`. They are not duplicated rules — each guards a different field — so `require_non_empty_str` exists for the sixteenth caller while existing sites migrate as they are touched. Six single-sited positive-int checks likewise remain (`prepare_batch_size`, `n_conformers`, `DockingBox.size`, `solvation.distance_nm`, atom serial, `docking.timeout`). "A helper exists" does not oblige a 400-line mechanical diff.

**Audit re-run, as evidence rather than assertion:** duplicate `top_n`, `workers` and box-exclusivity rules all gone; four `validate_exclusive_box_modes` call sites; the intentional remainders as listed above.

**Tests.** 30 in `tests/unit/test_validation_module.py`, including two source-level guards that fail if an inline check is reinstated beside a delegating call. Source inspection in tests is normally undesirable; it is justified here because the regression is architectural rather than behavioural — two copies of a rule pass every behavioural test until they drift. One existing test was updated: it pinned a message the consolidation legitimately reworded, and now asserts semantic content instead.

Related: DD-128 (whose fourth box mode exposed I4), DD-131 (whose single conversion site follows the same principle), `docs/INTERFACE_CONSISTENCY_AUDIT_2026Q3.md` (findings I4 and the duplication hazards), DD-133 (the resume split is the last known instance of this pattern, and is semantic rather than scalar so these helpers will not serve it).

---

## DD-133 — [IMPLEMENTED] `resume` is a three-valued policy with one semantic owner, not a boolean split across two modules

**Status: IMPLEMENTED, 2026-08-03.**

**Problem.** `execution.resume` was a boolean, and the single question it answered — *is there a usable checkpoint here, and what should happen about it?* — was answered in three unrelated places that did not know about each other:

* `RunConfig.__post_init__` enforced `resume` XOR `overwrite`;
* `InteractionDatasetWriter._open_for_resume` enforced that the two CSVs exist;
* `RunEngine.run` computed `is_resuming = config.resume and interactions_csv.exists() and summary_csv.exists()`, then separately required `run_provenance.json`.

This is the same shape DD-132 removed for scalar rules, and the last known instance of it. It is not a scalar rule, though — `require_positive_int`-style helpers cannot serve it, because the thing being validated is not a value but a *directory state*. The new owner answers "is this checkpoint usable?", which needs its own vocabulary.

**A correction to the premise this work started from.** The plan of record assumed the existing boolean meant "require existing outputs and append", with `_open_for_resume`'s existence check as the reason a default flip was impossible. Reading the actual call graph shows otherwise: `RunEngine` is the only non-test caller of `InteractionDatasetWriter(..., resume=True)`, and it passes `is_resuming`, which is already false when the CSVs are absent. That existence check was therefore unreachable from the product path, and today's `resume: true` already degrades to a fresh run — i.e. today's boolean means **`auto`, not `always`**. The real blocker on a default flip was never existence; it was the XOR with `overwrite`, which would have made every `--overwrite` invocation fail the moment `resume` defaulted to on.

The consequence is recorded rather than smoothed over, because it changes which invariant is checkable: **current behaviour is preserved under `auto`** (the new default), and `always` is a strictly stricter mode that did not previously exist. The three-mode design is unchanged.

**The three modes.**

| mode | no checkpoint | resumable checkpoint | completed or unusable checkpoint |
|---|---|---|---|
| `auto` (default) | fresh run | resume | error |
| `always` | error | resume | error |
| `never` | fresh run | fresh run (subject to normal output preflight) | fresh run (subject to normal output preflight) |

`auto` never *silently* starts fresh over an existing checkpoint. "No checkpoint at all" and "a checkpoint that cannot be used" are different situations and only the first is safe to proceed from; treating the second as "just start over" would clobber real prior output. This is what makes `auto` safe as a default.

**Checkpoint validity, defined exhaustively.** `validation.classify_checkpoint` is the single owner. The checkpoint is the set `interactions.csv` + `interactions.summary.csv` + `interactions.run_provenance.json` (+ `interactions.ranking_state.jsonl` when ranking is active), and it classifies into exactly four states:

* **`absent`** — neither CSV exists. Nothing has been written here.
* **`resumable`** — both CSVs exist, `run_provenance.json` exists, and the completion marker does not. This is an interrupted run.
* **`complete`** — the completion marker (`run_manifest.json`, written only after a run finishes all of its real work) is present. A finished run is not a checkpoint. Resuming one would append to outputs that are already final.
* **`unusable`** — anything else: exactly one of the two CSVs present (a run that died between creating them, or a partly-deleted directory), or both CSVs without `run_provenance.json` (nothing to verify configuration compatibility against).

The caller supplies the completion-marker path rather than the owner deriving it, because `run_manifest.json`'s location is configurable (`output.run_manifest`); the owner stays free of workflow-config knowledge and remains a leaf.

*Partial* outputs — a truncated final CSV row, a truncated `ranking_state.jsonl` line — are deliberately **not** an `unusable` classification. They are the expected symptom of a mid-write crash and are tolerated one row deep by `read_completed_candidates`/`read_ranking_state` (DD-058E decision 4), which is exactly the case resume exists for. Classification answers "which files are here"; content-level recovery stays where it already worked.

**The `overwrite` interaction, which is where the old XOR died.** `resolve_resume_decision` owns it:

* `never` + `overwrite` — fine, overwrite.
* `auto` + `overwrite` — overwrite wins and the checkpoint is ignored. `auto` is the default, so this is the only resolution under which `--overwrite` alone keeps meaning what it has always meant. Not an error, because the user never asked for `auto`; it is simply not selected.
* `always` + `overwrite` — an error, and now a *real* contradiction rather than a blanket one: the user explicitly demanded a resume and explicitly demanded destruction of the thing to resume from.

So the old XOR is not deleted, it is narrowed to the case where it was ever true.

**Errors are translated, never redefined.** `classify_checkpoint`/`resolve_resume_decision` raise `ValueError` with the diagnosis; `workflow_config` re-raises as `WorkflowConfigError`, `RunEngine` as `DockingRunnerError`, matching DD-132's rule that the constraint is shared and the presentation is not. No layer re-decides whether a resume is permissible.

**Interface.** YAML `execution.resume: auto | always | never`. CLI `--resume [auto|always|never]`, where the bare flag means `always` — a user who types `--resume` is asserting there is something to resume, and failing loudly beats silently doing a fresh run. An omitted flag is `None`, so CLI-explicit beats YAML beats the `auto` default; the old "either spelling being true turns it on" merge (DD-058E decision 11) cannot express three values and is retired. Booleans in YAML are rejected with a message naming the replacement, rather than silently mapped.

**Manifest.** `resume_mode` (always recorded), `resume_used`, `resumed_compound_count`, and `checkpoint_state` — the classification the run actually acted on. Resume behaviour is reproducible from the manifest alone: mode plus observed state determines the decision, and both are now present. Previously only `resume_used` was recorded, which could not distinguish "resume was off" from "resume was on and found nothing".

**Scope.** `md.execution.resume` (DD-069/DD-076, `md_resume.py`, ledger-driven) is a separate subsystem with separate artifacts and is untouched. Unifying the two vocabularies is a defensible future DD, but doing it here would have doubled a migration that already spans the docking path's parser, CLI, engine, writer and manifest.

**Tests.** `tests/unit/test_checkpoint_policy.py` covers the classification and resolution matrix directly; the seven required regression scenarios (first run under `auto`, interrupted run under `auto`, missing checkpoint under `always`, incompatible checkpoint, partial checkpoint, `never`, and each `overwrite` interaction) are covered across that file and the existing resume suites, which were migrated rather than rewritten.

Related: DD-058E (the original checkpoint/resume design, whose artifacts and decisions 3/4/8/9/10 are all preserved), DD-132 (the one-semantic-owner invariant this completes), DD-131.

### DD-133 addendum — the resume fingerprint was incomplete in two more places (2026-08-03)

Found by the same cross-DD audit that produced the DD-128 addendum, and recorded separately because the two fixes have different causes. `autobox_residues` was missed by a *new* feature; `ligand_reference` and `validate` had been missing since long before, in a function that was otherwise carefully maintained.

Both fields were already classified as output-changing by the project itself. `workflow_config.py`'s `effective_configuration` block states, in source, that `ligand_reference` "supplies trusted bond order/aromaticity/stereochemistry for an unannotated ligand PDBQT; chemistry drives interaction typing, so two runs differing here report different interactions from identical poses", and that `validate` "is a real gate; skipping it lets complexes through that would otherwise be rejected, changing which compounds appear in the output at all". Neither appeared in `resume._snapshot_effective_config`.

The failure mode is the one decision 9 exists to prevent, in two flavours. Resuming across a changed `ligand_reference` appends interaction rows typed against one chemistry to rows typed against another, in a file with no column recording which is which. Resuming with `validate` turned off admits complexes to the second half of a run that the first half would have rejected — the output is then a mixture of two admission standards, and the manifest records only the second.

**What makes this an oversight rather than a policy** is that every *other* field the manifest flags as output-changing — `allow_salts`, `optimize_existing_3d`, `include_hetatm` — was already compared. There was no line to draw that would have included those three and excluded these two.

### The test that would have caught all three

The DD-128 addendum added a completeness test, and it was scoped to box inputs because a box input was the bug in hand. **It passed for a full day while `ligand_reference` and `validate` were still missing.** That is the generalizable failure: a property test written to the shape of the last defect inherits that defect's blind spot, and it does so while reporting success.

The replacement asserts a property over the *whole* of `RunConfig`: every field is either compared on resume, or named in an explicit `_NOT_COMPARED_ON_RESUME` set with a recorded reason. There is no third category. A newly added field is treated as compared **by default** and fails the suite until someone makes the call — which inverts the incentive that let all three omissions through, since previously the silent option was also the passing one. The excluded set holds only execution context (`workers`, `resume`, `overwrite`, `quiet`, `dock_only`, `prepare_batch_size`), output destinations, and input binding (`ligands`, `id_column`, `smiles_column`, `sheet`, whose library *contents* are pinned by `candidate_index` ordering rather than by the path).

The narrower box-input test is kept alongside it rather than deleted: it subsumes nothing, but a failure in it points straight at the box subsystem instead of at a list of field names.

**Scope.** Two dictionary entries and the tests. No other resume behaviour changed — not the classification of modes, not `resolve_resume_decision`, not `_RANKING_STATE_FIELDNAMES`, not the `md.execution.resume` subsystem. Adding fields to the fingerprint means checkpoints written before this entry refuse with a named mismatched field, which is the correct direction and the same consequence DD-134 recorded for `poses_per_compound`.

Related: DD-058E decision 9 (the compatibility check these complete), DD-128 addendum (`autobox_residues`, the same defect class and the too-narrow test this replaces), DD-134 (whose snapshot addition prompted the audit), DD-062B (which classified these fields as reproducibility-relevant in the manifest), DD-130 (the rule that manifest-recorded parameters must carry a conscious decision — this is that rule applied to the resume fingerprint rather than to the YAML).

## DD-134 — [IMPLEMENTED] Multi-pose interaction analysis, without changing the compound as the unit of processing

Docking produces many poses per compound; Dock2MD has always analyzed exactly one of them. Everything downstream of reconstruction — PLIP, `interactions.csv`, the retained complex, the ranking row — has therefore described a single representative pose, even though the engine's other poses were sitting in the same output file, already scored, and often only a few tenths of a kcal/mol behind. `interactions.poses_per_compound` lifts that limit: analyze the top N poses, keep every one of their interaction records, and export every complex that was analyzed.

The whole design follows from one sentence, and every question below was decided by applying it rather than case by case:

> **Per-pose analysis must never change the identity of the processing unit.** The processing unit remains one compound. Pose-level information belongs only in pose-level artifacts (interactions, retained complexes, manifests), while summaries, ranking, and resume remain compound-level.

That is why this entry is mostly about what does *not* change. `final_ranking.csv` keeps exactly one row per compound; `summary.csv` keeps exactly one `ProcessingSummaryRecord` per compound; `ranking_state.jsonl` keeps DD-058E's `candidate_index`-keyed row and DD-133's `{candidate_index: row}` resume key. `interactions.csv` was already the pose-level artifact — `InteractionRecord` has carried a `pose` field since DD-047, and today it simply never holds more than one distinct value per compound. Nothing about its schema changes; it just finally gets used for what it was shaped for.

### Where the key lives

`interactions.poses_per_compound`, not a new `analysis:` section. The proposal that started this was `analysis: {poses_per_compound: 5}`, and the more general name is genuinely attractive if this stage ever grows beyond PLIP. But no `analysis` section exists in `_TOP_LEVEL_KEYS`, whereas `interactions:` does, already carries `enabled`, and *is* the stage that consumes the poses. Adding a seventh top-level namespace to hold one key — a key whose entire meaning is "how many poses does the interaction stage look at" — buys a naming option at the cost of a real discoverability split: a reader looking for interaction behaviour would have to know to look somewhere other than `interactions:`. If a future stage needs the same number for a different purpose, that is the moment to reconsider, and renaming with an alias is the mechanism DD-127 already established.

Default `1`, which is exactly today's behaviour — not approximately, see the next section. `interactions.enabled: false` with `poses_per_compound` greater than 1 is a contradiction and is rejected at parse time, matching how `eligibility`, `binding_requirements` and interaction-derived ranking metrics already refuse when interaction data is switched off.

### The cohort is the representative ordering generalized from 1 to N, not a second rule

This is the load-bearing decision, and the obvious phrasing of the feature gets it wrong. "Analyze the top N poses by docking score" sounds right and is wrong, because the representative pose is *not* selected by docking score — DD-050 §8 selects it by the ranking layer's declared `primary_metric`, which for a GNINA run may be `cnn_affinity` or `minimized_affinity`. A cohort ordered by docking score would not reliably contain the representative, and `poses_per_compound: 1` would then silently change which pose a `cnn_affinity` run analyzes. "Backward compatible" would have been true only for the default metric.

So the cohort is ordered by the same key `select_representative_record` already uses: the primary metric's value in that metric's direction, ties broken by lowest pose number. Two consequences fall out for free, and both are properties rather than checks:

- `poses_per_compound: 1` is byte-identical to today for *every* primary metric, not just `docking_score`, because the cohort's single member is by construction the record `select_representative_record` would have returned.
- The representative is always `cohort[0]`. It cannot fall outside the analyzed set, and no code has to reconcile "the representative" with "the poses we looked at".

When ranking is inactive there is no declared primary metric, and the ordering is the native `DockingScore` one — which is the same function called with `docking_score`, already documented as byte-identical to native best-pose selection. One ordering rule serves both paths.

The ordering is also, necessarily, **pre-analysis**. `POSE_SELECTABLE_METRICS` (`workflow_config.py`) has always refused interaction-derived metrics as `primary_metric`, and its recorded justification was mechanical: choosing by hydrogen-bond count "would require per-pose PLIP". This entry removes that obstacle, so the justification must be replaced before someone reasonably proposes lifting the restriction. **It survives on statistical grounds.** Selecting the pose with the best hydrogen-bond count out of N and then reporting that count is optimizing over N draws and reporting the maximum as an estimate; the reported value is biased upward by construction, and the bias grows with N. Post-selection inference is the failure, not per-pose PLIP's cost. `primary_metric` is correspondingly **not** split into a ranking metric and a pose-selection metric — an earlier proposal to do so was withdrawn, because it solved a bias problem that `POSE_SELECTABLE_METRICS` already prevents, at the cost of giving one coherent responsibility (*determine the representative pose used for compound evaluation*) two names.

### One owner

Per DD-132's discipline, the rule has exactly one home and everything else consumes its result. Two pose-selection implementations already existed — `ranking.select_representative_record` and `score_selection._best_pose_per_compound` — and a third was the thing most worth avoiding here.

`ranking.select_pose_cohort(records, primary_metric, count)` is the owner: the ordered top-`count` records for one compound. `select_representative_record` becomes a one-line caller of it (`cohort[0]` with `count=1`), so the existing selection semantics are not re-implemented but *inherited*, and every existing test of that function is now also a test of the cohort's ordering.

The pipeline half has a single owner too. `run_engine._analyze_pose_cohort` is the one place that goes generated poses → cohort → reconstruct → PLIP → normalize, called from the one site the pre-implementation audit identified (`_execute_candidate_pipeline`, where a compound previously collapsed to a single `representative`). No other module learns that `poses_per_compound` exists as a concept: it is plumbed as a plain integer through `RunConfig` and the worker-initializer globals exactly as `workers` and `dock_only` are, and the parallel path gets multi-pose analysis without a line of pose-aware code of its own.

### Failure is per-compound, because the compound is the unit

If reconstruction or PLIP fails on a *non-representative* pose, the compound does not fail. That pose contributes no interaction records and no exported complex, the failure is logged, and analysis continues — losing a supplementary pose is not losing the compound. If the same failure hits the **representative** pose, the compound fails exactly as it does today, with the same `reconstruction` / `plip_analysis` / `interaction_normalization` failure stages and the same funnel counters. The funnel keeps counting compounds, never poses, for the same reason: it is a compound-level summary, and a `reconstruction_failure_count` that mixed the two would be uninterpretable at a glance.

`ProcessingSummaryRecord` keeps its `pose` field pointing at the representative and its `interaction_count` reporting the **representative's** interaction count — not the cohort total. A row carrying one pose number next to a count aggregated over five poses would be internally inconsistent, and the aggregate has a home already: `interactions.csv` holds every record, pose-labelled, and can be grouped. The consequence is deliberate and worth stating plainly, because it will look like a discrepancy to anyone who checks: with `poses_per_compound: 5`, `interactions.csv` legitimately contains more rows than the summary's `interaction_count` column totals.

Eligibility and the query fingerprint are likewise computed from the representative alone. Evaluating eligibility against the best of N poses would re-introduce precisely the post-selection bias the metric restriction exists to prevent, one layer down.

### Retention exports every analyzed pose

With `keep_complexes` enabled, every pose in the cohort is written — not just the representative. Writing one complex while having analyzed five would read as data loss to anyone comparing the directory against `interactions.csv`. No writer change was needed: `ComplexWriter.write` has always taken a `pose` argument and always embedded it in the filename (`{identifier}_pose{n}_complex.pdb`), so the retained files are already distinguishable and already sorted sensibly. A write failure on any pose stays non-fatal and logged, as it is today.

### The resume decision, made deliberately

`resume._RANKING_STATE_FIELDNAMES` is a strict frozenset validated on every resumed checkpoint, refusing on any mismatch. Adding a field to `CompoundRankingRow` would therefore be safe but not free: old checkpoints would correctly refuse, and every in-flight run would become unresumable on upgrade.

**No field is added, and this is a consequence rather than a concession.** The ranking row records the compound's representative pose and the values derived from it; multi-pose analysis changes neither, because the representative is still chosen pre-analysis by `primary_metric` and is still `cohort[0]`. There is no compound-level quantity that N poses changed, so there is nothing new to persist — which is the governing invariant showing up as an absence of work. `ranking_state.jsonl` written before this entry therefore still satisfies `_RANKING_STATE_FIELDNAMES` exactly.

*Corrected 2026-08-03 (cross-DD audit).* An earlier draft of this section went on to claim that checkpoints written before this entry remain resumable. That is false, and the distinction matters: the ranking-state *schema* is unchanged, but `run_provenance.json` compares whole snapshots, so gaining `poses_per_compound` below makes a pre-DD-134 checkpoint refuse with `mismatched field(s): ['poses_per_compound']`. Refusing is the correct direction and is how every new scientific-config key behaves — the error was stating otherwise, not the behaviour. `tests/unit/test_multipose_analysis.py` now pins the refusal.

That leaves one real hazard, and it is handled in the right place. Resuming a run with a *different* `poses_per_compound` would produce an `interactions.csv` whose early compounds carry one pose and whose later compounds carry five — a file that is heterogeneous in a way no column records. `poses_per_compound` is therefore added to `resume._snapshot_effective_config`, the scientific-output fingerprint DD-058E decision 9 compares on resume, so changing it refuses fast with the existing message rather than producing a quietly mixed dataset. It belongs there and not among the execution-mode knobs (`workers`, `keep_*`, `overwrite`, `resume`) for the obvious reason: it changes what is computed, not how the computation is scheduled.

### Not in scope

Per-pose ranking rows (Option B — one `final_ranking.csv` row per pose) was considered and rejected: it changes what the file *is*, and downstream consumers depend on compound-level row identity. Pose clustering or RMSD-based diversity selection within the cohort is a real idea and a different one; the cohort here is the top N by the declared metric, with no diversity criterion. Aggregate pose-derived columns in `final_ranking.csv` (consensus contacts across the cohort, pose-count of a given interaction) are the natural next entry and are deliberately absent from this one — they are compound-level *summaries of* pose-level data, which is exactly the boundary that deserves its own deliberate crossing rather than being smuggled in alongside the mechanism.

### Tests

`tests/unit/test_multipose_analysis.py` covers the ordering owner directly: that `select_pose_cohort` returns the representative first, that `count=1` reproduces `select_representative_record` for a non-`docking_score` primary metric (the regression the "top N by docking score" phrasing would have caused), that a cohort larger than the available pose count is clamped rather than raising, and that ties break by lowest pose number. The configuration surface is covered for the default, for parse-time rejection of a non-positive value and of the `enabled: false` contradiction, and for the resume-compatibility refusal when the value changes between runs.

Related: DD-050 §8 (representative-pose selection, whose ordering this generalizes), DD-047 (`InteractionRecord.pose`, the pose-level field this finally exercises), DD-051 §4 / DD-049 (the ranking metrics that stay compound-level), DD-058E (checkpoint artifacts and the decision-9 compatibility check), DD-133 (the resume key that must not change), DD-132 (the one-semantic-owner discipline this follows), DD-058F2/DD-058H (the retention layout and filename sanitization the exported poses reuse), DD-127 (the alias mechanism available if `interactions:` ever becomes the wrong home).

## DD-135 — [IMPLEMENTED] Reproducibility and checkpoint detection become independent of invocation style

`dock2md run` has two entry points — a workflow YAML, and CLI flags — and until this entry they produced different *kinds* of run. The YAML path wrote a run manifest, `PROVENANCE.md` and `CITATION.txt`; the flags path wrote none of them. That looked like a documentation-coverage gap for years. It was not. It was a correctness defect, and the audit that found it is worth stating before the design, because the design follows from it directly.

**An optional provenance artifact was load-bearing for resume safety.** `run_engine._resolved_manifest_path()` returned `None` whenever no workflow was present, and that same value was passed to `classify_checkpoint` as its `completion_marker`. A flags-only run therefore could never be classified `complete`: the artifact that identifies a finished run was the very artifact that path never wrote. Since `RunProvenance` *is* written unconditionally, a **finished** flags-only run left exactly the file set that `classify_checkpoint` reads as `resumable`, and DD-133's `auto` default resumed it — with `check_existing_outputs` skipped, because resuming legitimately suppresses that gate.

DD-133 reasoned that `auto` is safe as a default because four states are distinguished, and "a finished run (identified by `run_manifest.json`)" refuses. That reasoning was correct and remains correct. What it did not say — because nothing at the time made it visible — is that it holds only for the half of the entry points that write a manifest.

So this entry is not "give the flags path a manifest." That would fix the symptom and leave the coupling for the next person. **Completion detection and provenance generation are separated, and the shared configuration model that both paths were missing is built once.**

### Decision 1 — the effective-configuration builder moves to a shared owner

`workflow_config.py` was the sole constructor of the `effective_configuration` dictionary, and that was never a duplication problem — there has only ever been one builder. It was a *placement* problem: the one builder lived inside the YAML loader, so a run that never parsed YAML structurally could not have one.

`run_manifest.build_effective_configuration(run_config, *, interactions_enabled=True)` is now that owner. Three properties made this the right home rather than a new module: `run_manifest.py` already owns `RunStageDetail.effective_configuration`, the field this dictionary populates; it imports nothing but the standard library and `__version__`, so no import cycle is created by `workflow_config.py` calling into it; and `run_engine.py` already imports from it.

The function is a pure function of an already-constructed `RunConfig`, and reads it by attribute rather than by importing the type — the same duck-typed convention `resume._snapshot_effective_config` already uses on the same object. That is what lets a leaf module accept a config it cannot import.

Eighteen of the nineteen keys were already sourced from `run_config` before this change; the migration is therefore a move, not a rewrite, and the YAML path's output is unchanged key-for-key. The nineteenth, `interactions_enabled`, has no `RunConfig` field and is passed explicitly, defaulting to `True`.

**`interactions_enabled` is deliberately not given a `RunConfig` field.** It has no runtime effect anywhere — `RunEngine` never reads it, and it functions purely as a parse-time guard rejecting interaction-derived ranking metrics. Adding it to `RunConfig` would advertise a runtime switch that does not exist. The flags-only default of `True` is factually correct for that path: it always analyses interactions unless `dock_only` stops the pipeline earlier. The larger question — that the key's documented meaning ("disable PLIP") does not match its behaviour — is a real defect and is **not** in this entry's scope.

Neither alternative from the audit was taken. Duplicating the builder for the flags path would recreate exactly the second-source-of-truth hazard DD-132 exists to remove. Synthesising a fake `WorkflowConfig` merely to obtain the dictionary would make an internal type mandatory for a path that has no workflow, and would encode "there is always a workflow" as an invariant precisely where it is false.

### Decision 2 — completion is its own signal, carried by the artifact that is always written

"This run finished" and "this run's provenance was requested" are different facts with different audiences. One is a safety interlock for resume; the other is a document for a reviewer. Coupling them is what made an opt-in feature govern a correctness property.

Completion is now recorded as a `completed_at` timestamp written into `run_provenance.json` at the end of a successful run, owned by `resume.py` — the module that already owns that file. That artifact was chosen over a new marker file for reasons that are all pre-existing properties rather than new construction: it is already written unconditionally by **both** entry points on every fresh run, it is already the file `classify_checkpoint` consults for compatibility, and completion is a resume concept, so it belongs with the resume subsystem rather than beside publication output.

`classify_checkpoint` now takes `completed: bool` instead of `completion_marker: Optional[Path]`. The distinction matters for layering: the function previously had to know that completion was identified by a file at a caller-configurable location, which is knowledge of output layout. It now receives a fact and applies policy, which is what a leaf validation module should do. Its four states, their meanings, and every decision in `resolve_resume_decision` are untouched.

**DD-133's semantics are preserved exactly, including for checkpoints already on disk.** The caller computes `completed` as *"the provenance file records a completion, **or** a run manifest exists at the resolved location."* The second clause exists only for continuity: a run finished under DD-134 or earlier has a manifest and no `completed_at`, and must keep classifying as `complete` rather than silently becoming resumable on upgrade. Resume correctness no longer *depends* on the manifest, but a manifest is still honoured as evidence. New runs satisfy the first clause on both paths.

### Decision 3 — `RunConfig.run_manifest`, and why `ScreenConfig` stays a boolean

`run_manifest` had three shapes across four configs: `Optional[Path]` on `InteractionsConfig` and `FingerprintConfig`, `bool` on `ScreenConfig`, and **absent** on `RunConfig`, which reached the value indirectly through the workflow object. That is DD-131's `keep_complexes` defect in a second key, and it stayed invisible because `RunConfig` routed around it.

`RunConfig.run_manifest` now accepts `True`/`False`/an explicit path and normalises to `Optional[Path]` in `__post_init__`, defaulting to `True` — resolved to a `run_manifest.json` sibling of `csv_output`, which is exactly where DD-062B already placed it for workflow runs. The default is what makes the two entry points equivalent; it extends the YAML path's existing always-write behaviour rather than inventing a policy.

The normalisation sits at the **`RunConfig` boundary**, not in the YAML parser where DD-131 put `_resolve_retention`. That is a deliberate difference, and the reason is this entry's whole objective: a rule living in the YAML parser cannot serve a path that does not parse YAML. DD-131's placement was correct for a YAML-only key; the same placement here would have reproduced the Decision 1 problem one key over.

`run_engine._resolved_manifest_path()` no longer consults the workflow at all — it reads `self.config.run_manifest`, so every engine now gates manifest writing on its own config field, and `run_engine` stops being the one engine with a different rule. The workflow's `output.run_manifest` continues to win when set; it now flows into `RunConfig` at construction rather than being read back out of the workflow later.

**`ScreenConfig.run_manifest` stays `bool`, and this is a decision rather than an omission.** `screen` fixes every output under a single `output_directory`, so it derives the manifest location from that directory; a user-supplied path would have nothing to be relative to and would break the self-contained-output property that config's docstring commits to. This is the same rationale DD-131 recorded for `keep_complexes` on the same class. `InteractionsConfig` and `FingerprintConfig` keep `Optional[Path]` with no default: for those commands a manifest is genuinely opt-in, and there is no always-write behaviour to preserve. Unifying all four behind one shape is defensible future work; doing it here would have meant changing three commands' public APIs inside an entry about a fourth.

### Decision 4 — three provenances, named once, with no fourth added

Three distinct concepts already share the word, two of them sharing a prefix. They are recorded here so the vocabulary is settled:

| Name | Module | What it is |
|---|---|---|
| `RunProvenance` | `resume.py` | The **resume fingerprint** — a snapshot of scientific configuration, compared before a resume is allowed |
| `RunProvenanceDetail` / `capture_run_provenance` | `run_manifest.py` | **Execution provenance** — python version, platform, dependency versions, git commit |
| `write_provenance_markdown` / `write_citation_file` | `publication_provenance.py` | **Publication provenance** — the human-readable `PROVENANCE.md` and `CITATION.txt` |

Each has exactly one owner, and no ownership boundary moves in this entry. No fourth abstraction is introduced: completion is a field on an existing artifact, not a new provenance concept.

**Nothing is renamed.** `RunProvenance` → `ResumeFingerprint` would read better and is mechanically safe, but it touches every resume test for no behavioural gain, and renaming a class across a subsystem inside an entry that also changes that subsystem's semantics makes the diff hard to review for the property that actually matters. The module docstrings now state which of the three each file owns, which is the part that was actually missing.

### Not in scope

The `interactions.enabled` semantic defect (Decision 1). The six scientific-policy parameters that still have no YAML representation — that is DD-130's deferred Rule 2. CLI/YAML flag asymmetries. Unifying the four `run_manifest` shapes. Checkpoint-compatibility ownership across `validation.py` and `resume.py`, which was examined and found to be a deliberate layering constraint rather than a violation: `validation.py` is a leaf that cannot import `resume.py`, which is why "what state is here" and "is this configuration compatible" are answered in different modules with different error types.

### Verification

The four claims this entry makes are each pinned by a test rather than argued. That both paths produce equivalent reproducibility metadata is asserted by building a `RunConfig` and comparing `build_effective_configuration` against the workflow loader's own output for the same inputs — an equality assertion, not a spot check of chosen keys. That completed runs are recognised regardless of invocation style is asserted by classifying a checkpoint whose provenance records completion, with **no manifest present at all**, which is the exact configuration that previously misclassified. That existing behaviour is preserved is asserted by classifying a legacy checkpoint — manifest present, no `completed_at` — and requiring `complete`.

The regression test that matters most asserts the property this entry exists to establish: **completion detection must not depend on manifest generation.** It classifies the same finished run twice, once with a manifest and once without, and requires the same verdict. That test fails against the pre-DD-135 code.

Related: DD-133 (the resume policy whose safety premise this completes, semantics unchanged), DD-132 (the single-owner principle Decision 1 follows), DD-131 (the bool-or-path pattern Decision 3 extends to a shared boundary), DD-062B (which established always-write manifests and publication provenance for workflow runs), DD-058E decision 9 (the compatibility check `run_provenance.json` serves), DD-134 (`poses_per_compound`, carried through the moved builder unchanged), `docs/INTERFACE_CONSISTENCY_AUDIT_2026Q3.md` (findings C1/I5).

## DD-136 — [IMPLEMENTED] Two hardcoded `.mdp` values that were never anyone's scientific choice: solute/solvent temperature coupling, and a force-field-specific non-bonded cutoff

This entry deliberately changes scientific behaviour. Every prior GROMACS run this project has produced used the settings it replaces, so the before/after evidence is part of the entry rather than an appendix to it.

Both defects come from the same structural cause and are fixed together for that reason: `mdp_generator.py` held literal constants for values that belonged to a policy object, and because those constants were correct for the force-field family most heavily exercised (CHARMM36) and produced runs that completed without error, nothing surfaced them. Neither was a bug in the sense of a crash or a wrong number in a report. Both were choices no one made.

### Defect 1 — `tc-grps = System` is the configuration GROMACS's own guide warns against

All three MD stage templates hardcoded `tc-grps = System`, coupling the entire system to a single thermostat. GROMACS's user guide addresses this case directly: it states that "for a protein simulation, using `tc-grps = Protein Non-Protein` is usually best", and names the single-group configuration as the route to the hot-solvent/cold-solute artifact, citing Lingenheil et al. (2008). The mechanism is that solute and solvent exchange energy with the cutoff differently, so a single thermostat lets the solvent run warm while the solute runs cold — the two are held at the correct *average* while neither is at the correct temperature.

The fix is `tc-grps = Protein non-Protein`, with `tau-t` and `ref-t` supplying one value per group.

Two things this deliberately does **not** do. It does not split the ligand into its own group: the same guide warns against over-splitting ("do not use separate thermostats for every component of your system"; "do not couple ions in aqueous solvent in a separate group from that solvent"), and a single small-molecule ligand has far too few degrees of freedom to justify its own thermostat. It does not introduce an index file: `Protein` and `non-Protein` are GROMACS's own default groups, generated by `grompp` from the topology alone, so the fix needs no `gmx make_ndx` step. Dock2MD builds no `.ndx` anywhere, and adding that pipeline stage to express a finer split would have been a larger change than the correctness problem warranted.

**Honest scope of the impact.** The artifact is most severe with the Berendsen thermostat, and Dock2MD's default is `v-rescale`, which exchanges energy stochastically and correctly. The existing validation corpus is therefore unlikely to be invalidated by this, and the evidence below bears that out. That is a mitigating fact about the severity, not a defence of the setting: the corpus was run in a configuration the engine's own documentation advises against, and no reviewer reading a generated Methods section could have known that from Dock2MD's output.

### Defect 2 — the cutoff was hardcoded while the treatment applied *at* the cutoff was force-field-derived

`ForceFieldPolicy` owned `vdw_modifier`, `dispersion_correction` and `rvdw_switch_nm` — everything about how non-bonded interactions are treated approaching the cutoff — while `mdp_generator.py` wrote `rvdw = rcoulomb = rlist = 1.2` for every family regardless.

That split is internally inconsistent by construction, and the clearest demonstration is `rvdw_switch_nm`: a switch point is only meaningful *relative to* a cutoff, so a policy owning the switch but not the cutoff cannot express any family's convention except the one whose cutoff happens to match the hardcoded value. DD-081 hit exactly this wall and recorded it: it read Sage's own declared `cutoff = 9.0 A` and `switch_width = 1.0 A` off `openff-2.2.0.offxml`, could implement only the switch, derived `1.1 nm` by subtracting Sage's absolute switch width from Dock2MD's 1.2 nm rather than from Sage's own 0.9 nm, and flagged the result explicitly as inherited debt deferred to a later checkpoint. This entry is that checkpoint.

`cutoff_nm` moves onto `ForceFieldPolicy`, one value written to both `rvdw` and `rcoulomb` (never independently settable — no supported family uses a split cutoff):

| Family | `cutoff_nm` | Change | Source |
|---|---|---|---|
| GAFF2 / amber14sb | 1.0 → **reverted to 1.2** | none, net | Proposed as 1.0 from AMBER protein force fields' 8–10 Å parameterization (ff14SB at 8 Å, ff19SB/lipid21 testing at 10 Å) with plain cutoff plus analytical dispersion correction. **Reverted by measurement** — see the isolation section below |
| CGenFF | 1.2 | unchanged | CHARMM36's documented GROMACS convention (Huang et al., *Nat. Methods* 14:71, 2017; CHARMM36 GROMACS port) |
| CHARMM | 1.2 | unchanged | same |
| OpenFF | 0.9 | 1.2 → 0.9, `rvdw_switch_nm` 1.1 → 0.8 | Sage's own declared `cutoff`/`switch_width`, read off the offxml in DD-081 |

The GAFF2 row is the only one the isolation below overturned, and it is left visible in this table rather than quietly rewritten: the literature reasoning that produced 1.0 nm was sound, and a reader who repeats that reasoning deserves to find the measurement that contradicts it attached to the same row. OpenFF's 0.9 nm stands — the VAL-006 result says nothing about a family no corpus system uses, and 0.9 nm is declared by Sage's own `.offxml` rather than picked out of a published range.

The OpenFF pair moves **together** because it must: a 0.9 nm cutoff with a 1.1 nm switch is not merely inconsistent, it is a hard `gmx grompp` error. That coupling is now enforced by a table-wide invariant test rather than by whoever edits the table next remembering it.

CHARMM36's 1.2 nm being unchanged is the reason this went unnoticed for so long, and is worth stating plainly: every CHARMM run Dock2MD has ever produced already used the right cutoff. The hardcoded constant was not arbitrary — it was one family's correct value, generalized to all four by omission.

### Defect 3 (incidental, same templates) — `rlist` described the run inaccurately

Under `cutoff-scheme = Verlet`, GROMACS derives `rlist` from `verlet-buffer-tolerance` and overrides whatever the `.mdp` requested. The hardcoded `rlist = 1.2` therefore had no effect on any run, while reading like a setting to anyone inspecting the generated file. It is removed rather than corrected: there is no correct value to write, because the value is not ours to choose. This is not an unrelated cleanup bundled in — it is the third literal in the same four-line non-bonded block being fixed, and leaving it would leave the generated `.mdp` misdescribing the run in exactly the way this entry exists to stop.

### What deliberately did NOT change

`tau-t` stays at 0.1 ps, `tau-p` at 2.0 ps, `compressibility` at 4.5e-5, `nstlist`, PME settings, LINCS settings and COM removal all stay exactly as they were. This entry changes *which groups are coupled* and *where the cutoff sits* — deliberately not how tightly anything is coupled — so that the before/after evidence attributes cleanly to two changes rather than to a general protocol revision. Making `tau_t` user-settable is a separate, later entry.

`preparation_engine.py`'s `_DEFAULT_GROMPP_MDP` also carries `rvdw/rcoulomb/rlist = 1.2` and is **left alone**: it exists only to build a throwaway `.tpr` for `gmx genion`, never to integrate dynamics, so its cutoffs have no scientific meaning. Changing it would be the unrelated cleanup this entry avoids.

### Tests

The behaviour change is asserted on every MD stage, not one — the old `System` value was identical in all three templates, so a partial fix would have been easy to miss. `tau-t`/`ref-t` cardinality is asserted *structurally* (counts compared against `_TC_GRPS`) rather than by pinning one literal, because a mismatch there is a `grompp` refusal and because adding a third group later must not be able to pass silently. The cutoff is verified with a value belonging to no shipped family (1.4 nm), so the assertion cannot pass by coincidence against 1.0 or 1.2. `test_every_force_field_policy_declares_a_usable_cutoff` enforces `rvdw_switch_nm < cutoff_nm` across the whole policy table, so a family added later is covered without anyone remembering to add a case.

`test_execution_plan_is_engine_neutral_by_construction` gained `cutoff_nm` in its forbidden set. That guard lists field names by hand, so it only enforces DD-080's engine-neutrality for fields it already knows about — every new force-field-derived value has to be added deliberately, or the invariant keeps passing while covering less than it claims.

### Before/after evidence (real MD, measured)

A controlled paired experiment on VAL-005's own real prepared system (1CIL, human carbonic anhydrase II + ETS + catalytic Zn²⁺, 54,452 atoms, GAFF2/amber14sb): two 250 ps NVT runs from the identical equilibrated starting structure, identical `gen-seed = 42`, identical cutoffs, differing **only** in `tc-grps`. Isolating the coupling change from the cutoff change is the reason both were not varied at once.

| | `tc-grps = System` (before) | `Protein non-Protein` (after) |
|---|---|---|
| T(Protein) | 303.32 ± 5.47 K | 299.01 ± 3.72 K |
| T(non-Protein) | 299.16 ± 1.28 K | 299.48 ± 1.32 K |
| **solute − solvent** | **+4.17 K** | **−0.48 K** |

Statistics over the last 200 ps of each run. The solute/solvent temperature offset is real, systematic, and removed by the fix.

**How the "before" number was obtained, and why it had to be computed rather than read.** `gmx energy` cannot report per-group temperatures for the old configuration at all — with one coupling group there is only a single `Temperature` term. That is not an inconvenience, it is part of the finding: the misconfiguration was invisible to the tool a user would reach for to detect it. Both columns above were therefore computed identically from the velocities GROMACS wrote to the `.trr`, using the per-group degrees of freedom `grompp` reports for the two-group setup (Ndf is a property of the system and its constraints, not of how it is coupled, so the same values are correct for both runs).

**The estimator was validated, not trusted.** Applied to the *after* run, it reproduces GROMACS's own `.edr` values closely: computed 299.01 / 299.48 K against GROMACS's 300.21 / 299.95 K, with the per-group RMSDs matching to about 0.1 K (3.72 vs 4.03; 1.32 vs 1.31). The ~1 K absolute offset comes from element-guessed rather than force-field masses and applies equally to both columns, so the *difference* — the quantity this entry is about — is unaffected.

**Two honest qualifications.** First, the measured direction is the solute running *warmer* than the solvent, not the "cold solute" of the textbook description; the underlying defect is the same (with one thermostat neither subsystem is individually at the target), but the sign is reported as measured rather than as expected. Second, +4.2 K on 300 K is a modest offset, not a catastrophe — consistent with the prediction above that `v-rescale`, which exchanges energy correctly, mitigates the severe form of the artifact seen with Berendsen. The existing validation corpus is therefore very unlikely to be invalidated by this. That remains a statement about severity, not a defence: the corpus was run in a configuration the engine's own documentation advises against, at a measurable cost to equipartition, and nothing in Dock2MD's output disclosed it.

**Corpus re-validation — COMPLETED 2026-08-04, and it did not come out clean.**

All five GROMACS systems re-ran from `experiments/*/md_dd136.yaml` (byte-identical to each validated config except a redirected workspace, so the pre-DD-136 evidence is preserved rather than overwritten). Every run completed; every one wrote the DD-136 `.mdp` (`tc-grps = Protein non-Protein`, per-family cutoff, no `rlist`) and the full DD-137 capture. Minimum-image holds everywhere with room to spare (e.g. VAL-004: 1.0 nm cutoff against a 7.357 nm box).

The scientific comparison against each system's own validated finding:

| System | Force field | Cutoff before → after | Validated finding | Before | After |
|---|---|---|---|---|---|
| VAL-004 1RA2 | GAFF2 | 1.2 → 1.0 | Asp27 salt bridge | 1.000 | **1.000** |
| VAL-005 1CIL | GAFF2 | 1.2 → 1.0 | Thr199 H-bond | 1.000 | **1.000** |
| VAL-006 1HXW | GAFF2 | 1.2 → 1.0 | Asp25 / Asp29 catalytic dyad | 1.000 / 1.000 | **0.198 / 0.545** |
| VAL-007 3HTB | CGenFF | 1.2 → 1.2 (**unchanged**) | Ile27 / Asp70 / Gln102 | 1.000 / 0.990 / 0.980 | **1.000 / 0.980 / 0.980** |

Mean reference-interaction retention fell on every AMBER-family system (VAL-004 0.550→0.503, VAL-005 0.866→0.656, VAL-006 0.901→0.644) and **rose** on the CHARMM system (VAL-007 0.767→0.819).

**Two observations make this more than trajectory noise.** The degradation is selective: in VAL-006 the hydrogen-bond network collapsed while hydrophobic contacts held or improved (Val82 0.792→0.960, Leu23 0.762→0.921) in the same trajectory. Random divergence does not preferentially damage polar contacts and spare van der Waals ones. And the split follows the cutoff exactly — the one system whose cutoff did NOT change is the one that reproduced everything, and it received the `tc-grps` change alone.

**What this evidence cannot do is attribute.** All of these runs, before and after, used `gen-seed = -1`, so each pair is two independent 1 ns trajectories rather than a controlled comparison. The corpus answers "does the new code still reproduce the validated findings?" — for three of four systems, yes — but it cannot answer "did DD-136 cause the difference?". That is a real limitation of how the re-run was set up, not a property of the change.

VAL-007 nonetheless acts as an unplanned control, and its reading is the opposite of alarming: the `tc-grps` change alone, on the one system that received only it, cost nothing and slightly improved retention. Combined with the seed-matched temperature experiment above, the thermostat half of this entry is supported by two independent lines of evidence.

### Seed-matched isolation on VAL-006 — the cutoff caused it, and that half is REVERTED

The corpus could not attribute, so a controlled pair was run to do it. Two runs of VAL-006 (1HXW/ritonavir, HIV-1 protease, GAFF2) from `experiments/VAL-006_1HXW/md_cutoff{12,10}.yaml`: identical config, `protocol.seed: 42` in both, DD-136 coupling groups in both, differing **only** in `protocol.advanced.cutoff_nm` — using the override DD-138 had just introduced, which makes this an incidental end-to-end validation of DD-138 as well.

| VAL-006 run | `tc-grps` | cutoff | seed | Asp25 | Asp29 | retention |
|---|---|---|---|---|---|---|
| pre-DD-136 | System | 1.2 | random | 1.000 | 1.000 | 0.901 |
| DD-136 corpus | Protein/non-Protein | 1.0 | random | 0.198 | 0.545 | 0.644 |
| **arm 12** | Protein/non-Protein | 1.2 | 42 | **1.000** | **0.960** | 0.883 |
| **arm 10** | Protein/non-Protein | **1.0** | 42 | 0.980 | **0.119** | 0.787 |

Arm 12 carries the `tc-grps` change and restores the dyad, which **exonerates the thermostat grouping** — a third independent line of evidence for it, after the paired temperature experiment and VAL-007. Arm 10 is its seed-matched partner and degrades. **The GAFF2 cutoff reduction from 1.2 to 1.0 nm destroys the Asp29 catalytic hydrogen bond.**

**The comparison was verified rather than assumed.** Both arms' generated `.mdp` were read directly (`rvdw`/`rcoulomb` 1.2 against 1.0, `tc-grps = Protein non-Protein` and `gen-seed = 42` identical in both) rather than inferred from the input YAML. Both arms build a system of exactly 64,217 atoms in an 8.668 nm box with 20,327 waters and 4 Cl⁻ — so the solvation margin does not silently track the cutoff, which would have destroyed the isolation.

**It is not instability.** Arm 10 ran at 300.1 K, average pressure 7.9 bar, density 999.6 kg/m³, backbone RMSD mean 0.087 nm with a second-half standard deviation of 0.008 nm, and ligand centre-of-mass drift of 0.056 nm (max 0.135 nm). That is a healthy, converged trajectory that has specifically lost one polar contact — which is what makes the corpus run's selectivity observation (polar contacts collapsing while hydrophobic ones improved) mechanistic rather than a coincidence of divergence.

Reading arm 10 against the random-seed corpus run sharpens it further: at 1.0 nm the dyad hydrogen-bond network is unstable and *which* of the two contacts fails varies between trajectories (corpus: Asp25 0.198 / Asp29 0.545; arm 10: 0.980 / 0.119), whereas at 1.2 nm both are retained in both trajectories tested. The failure mode is the network's marginality at the shorter cutoff, not a specific residue.

**The revert, and the uncomfortable part.** `ForceFieldPolicy["GAFF2"].cutoff_nm` returns to 1.2 nm. This means Dock2MD's default is deliberately **not** the literature-standard AMBER value — 1.0 nm is standard, which is precisely why DD-136 adopted it. The honest statement is that the standard value degrades a validated finding on this system, and preserving the corpus that this project's evidence rests on outweighs matching a convention. The conservative direction is cheap in every sense but runtime: a larger vdW cutoff paired with `DispCorr` is not harmful, and with PME `rcoulomb` sets only the real-space/reciprocal split, with accuracy fixed by `ewald-rtol` at any radius. The cost is ~1.35× on VAL-006's equilibration (NVT 1004 s against 747 s). DD-138's `protocol.advanced.cutoff_nm` puts 1.0 nm one line of YAML away for anyone reproducing a published AMBER protocol, which is the right place for that choice to live.

**OpenFF's 0.9 nm is NOT reverted**, and deliberately not swept along. No corpus system uses that family, so no validated finding is at risk; and unlike GAFF2's 1.0 — a value Dock2MD selected from a published range — 0.9 nm is declared by Sage's own `.offxml`. Overriding a force field's own stated cutoff needs a stronger warrant than a neighbouring family's number having moved. Flagged in `force_field_policy.py` as untested, with the isolation to run if an OpenFF system ever enters the corpus.

**What this leaves standing.** The `tc-grps` change, the `rlist` removal, and the OpenFF row are unaffected. The three corpus systems that reproduced (VAL-004, VAL-005, VAL-007) did so under the old cutoff for VAL-007 and the new one for VAL-004/005 — meaning VAL-004 and VAL-005 tolerated 1.0 nm and VAL-006 did not, which is a statement about how marginal a given interaction network is, not about which systems are correct. Their pre-DD-136 evidence was never overwritten (every re-run went to a redirected workspace), so no validated finding needs re-establishing after this revert; the corpus returns to a cutoff it has already been validated at.

The evidence trail — the isolation driver, its log, and the corpus driver and log — is at `experiments/VAL-006_1HXW/evidence_DD136/`, moved off session scratch space deliberately: a number in this entry is only as auditable as the script that produced it. The four run workspaces (`run_output`, `run_output_dd136`, `run_output_cutoff12`, `run_output_cutoff10`) are on `/mnt/d` per the heavy-output convention.

A note on cost, since it was a real consequence of per-family cutoffs while they diverged: at 1.0 nm, VAL-005 (54,452 atoms) ran at 13.8 ns/day against VAL-007's 8.1 ns/day (55,010 atoms at 1.2 nm with force-switch), a 1.72× ratio tracking the neighbour-sphere volume ratio (1.2/1.0)³ = 1.728. With GAFF2 back at 1.2 nm that speedup is given up — the honest accounting is that DD-136 made AMBER-family runs faster and this revert makes them slow again, in exchange for a catalytic hydrogen bond.

### Method notes worth not re-deriving

**Seed-match the before/after pair from the start.** With `gen-seed = -1` each arm is an independent trajectory and no difference can be attributed to the change; such a comparison answers only "do the validated findings survive?". Launching the corpus unmatched cost a full day and a second round of 1 ns runs. Fix the seed *before* launching, not after something looks wrong.

**Keep a multi-part change separable.** This entry bundled two independent changes, one of which turned out to be supported and one not. Only the fact that they were separable — the cutoff was a single column of `ForceFieldPolicy` — made a partial revert cheap instead of a milestone-wide rollback.

All five `PROVENANCE.md` were re-rendered from their own `run_manifest.json` with the final renderer, so the Methods sections are consistent across the corpus (VAL-003 ran before DD-140 landed). The manifests themselves were not touched — only the derived document was regenerated.

Related: DD-081 (whose explicitly deferred cutoff debt this closes), DD-071 (which accepted the hardcoded cutoff as a known limitation), DD-066 (which put the non-bonded treatment on `ForceFieldPolicy` but not the cutoff), DD-080 (engine-neutrality of `ExecutionPlan`, which `cutoff_nm` respects), DD-063C (the per-stage blueprint), DD-073 (the `.mdp` template resources edited here).

## DD-137 — [IMPLEMENTED] The run already knew: capture the facts `PROVENANCE.md` could not state, without adding a single configuration key

The publication-reporting audit behind DD-136 produced a second finding that looked like the same defect and is not. DD-136 was about values nobody chose. This entry is about values that were chosen, applied, written to disk, and then never read.

**The distinguishing test is whether anything new has to be decided.** Nothing here does. Every value this entry adds to `PROVENANCE.md` was already sitting in the run workspace — in the solvated `.gro`, in the `.top`, in the `mdout.mdp` that `gmx grompp` writes on every single invocation, or on a `PreparationProvenance` field that simply stopped short of the manifest. That is why DD-137 adds **no YAML keys at all**, and why it can be adopted with zero risk to any existing configuration: a run that produces no capturable facts renders no new sections, and a run that produces them renders more.

### What was missing, and where it already was

**System composition.** The reproducibility checklists ask for box dimensions, total atoms, water count and salt content, presented as a table. Dock2MD recorded the *requested* box type and margin and the ion counts `gmx genion` reported, but never the box the system actually ended up with, its volume, its atom count, or its water count. All of it is stated plainly in the first two lines and the last line of the solvated `.gro` and in the `[ molecules ]` section of the `.top`.

**Effective simulation parameters.** This is the substantial one. Dock2MD's generated `.mdp` files state perhaps twenty settings; `gmx grompp` runs with roughly three hundred, and writes every one of them to `mdout.mdp`. The difference is not noise — it includes `fourierspacing`, `pme-order`, `ewald-rtol`, `lincs-order`, `lincs-iter`, `comm-mode`, `nstcomm`, `nstenergy`, `nstlog` and `nstcalcenergy`, all of which governed every simulation this project has ever run and appeared in no report it has ever produced. They are ordinary Methods-section content. Capturing `mdout.mdp` records the entire class in one step, and — importantly — does so *without* exposing any of them, which is the correct outcome: they are not values a user of this tool should be choosing.

The capture is deliberately a curated subset rather than all three hundred keys. Free-energy, pulling, AWH, rotation, electric-field, QM/MM and membrane-embedding blocks are inert for every system Dock2MD supports, and dumping them would bury the dozen values a reviewer actually asks about.

**Starting structure.** `receptor_source_path` and `receptor_force_field` already existed on `PreparationProvenance` and never reached the manifest. A SHA-256 digest is added alongside, because a path is not an identity: paths are reused, and preparation tools edit files in place. "The same starting structure" should be a checkable claim.

**Equilibration/production split.** The stage lengths were recorded per stage, scattered across four parameter blocks. The checklists ask specifically how a run was divided and how much production data was analyzed, so those numbers are now stated together, with the production frame count derived from the two declared values that determine it.

### Timing is load-bearing in one place

`mdout.mdp` is written into the working directory and **overwritten by the next stage's `grompp`**. Capture therefore happens immediately after each stage's `grompp` call, before its `mdrun`. Reading it at the end of a run — the obvious implementation — would have silently reported production's settings for all four stages, and would have looked entirely correct in any output anyone inspected.

### Failure posture

Every capture path degrades rather than raises. A missing or malformed `mdout.mdp`, an unreadable `.gro`, a `.top` without a `[ molecules ]` section: each results in a section being omitted, never in a simulation being reported as failed. This is enrichment reached *after* the science has succeeded, and it must never be able to invalidate it. The parsers return `None`; the capture helper swallows `OSError`/`ValueError` explicitly rather than by a bare `except`.

One parsing rule is worth stating because getting it wrong is invisible: only the **final** `[ molecules ]` section of a `.top` is honoured. A topology may carry the directive more than once through `#include`s, and GROMACS uses the last. Matching the first would report a pre-solvation composition for every solvated system — a plausible-looking number, wrong in exactly the place a Methods table is read.

### A defect DD-136 introduced, found here

`build_md_stage_detail` splits each stage's settings into "user-specified" and "Dock2MD-derived" against a hand-written set of three key names. DD-136 added a fourth force-field-derived key, `cutoff_nm`, and nothing failed — the new key fell through to the `user_declared` side, and `PROVENANCE.md` began reporting a force-field-derived cutoff as a value the scientist had chosen. A provenance document that confidently attributes the wrong authorship is worse than one that omits the field.

The set is now derived structurally from `ForceFieldPolicy`'s own dataclass fields, so any future policy field is classified correctly the day it is added, and the guard test asserts that property rather than the four current names. A test pinning the old three names would have kept passing straight through this regression — the same failure mode recorded elsewhere in this document for hand-maintained invariant lists.

### Tests

The capture layer runs no subprocess by construction, so it is tested against literal file fixtures trimmed from real run workspaces, with no GROMACS install: comment/blank-line handling, `-` versus `_` key normalization (GROMACS accepts both and echoes whichever the input used), the curated set actually filtering rather than passing through, absent keys being omitted rather than rendered as unknown, the nine-field triclinic box volume shortcut, and the last-`[ molecules ]`-section rule. Rendering is covered for the union-of-keys table keeping stage-specific rows (`emtol` at EM only, `tau-p` from NPT on) rather than dropping them, and for absent data producing no heading at all rather than an empty table.

Related: DD-136 (whose `cutoff_nm` exposed the authorship-classification defect fixed here), DD-098 (which wired `PROVENANCE.md` into `md run`), DD-062B (the publication-provenance renderer this extends), DD-067 (`MDStageDetail`, extended with three fields), DD-063C (the authorship split now derived structurally).

## DD-138 — [IMPLEMENTED] Six advanced protocol parameters, chosen by what researchers report and adjust — not by what GROMACS accepts

DD-136 fixed values nobody chose. DD-137 recorded values nobody read. This entry closes the third of the reporting audit's findings: values a scientist might legitimately need to choose and could not.

**The selection rule is the entire design, and it is a rule about restraint.** GROMACS exposes roughly three hundred `.mdp` settings. The audit's explicit constraint was that a parameter earns a place here only if the publication-reporting literature treats it as Essential or Commonly-reported **and** researchers genuinely adjust it — never merely because the engine accepts it. Six qualified.

| Key | Default (unchanged) | Why it qualified |
|---|---|---|
| `tau_t_ps` | 0.1 | Thermostat coupling constant. The best-practice guides name thermostat "type **and coupling constants**" as a required report item; 0.1/1.0/2.0 ps are all in common use |
| `tau_p_ps` | 2.0 | Same for barostats, and the standard remedy for the volume oscillations the GROMACS manual warns about with Parrinello-Rahman — which `pcoupl` already lets a user select, previously with no way to tune it |
| `compressibility_bar` | 4.5e-5 | The manual's own value is explicitly water at 1 atm / 300 K. Correct for this pipeline's default protocol, wrong at non-ambient conditions — a real scientific choice, not a knob |
| `emtol_kj_mol_nm` | 1000.0 | `em_nsteps` (the step ceiling) was already exposed while the convergence *target* was not. Minimization convergence criteria are commonly reported; exposing the ceiling alone was an asymmetry |
| `energy_output_interval_ps` | *none* | Bounds the resolution of Dock2MD's own `thermodynamics` analysis capability. Exposed because it is functionally meaningful **here**, not because GROMACS has `nstenergy` |
| `cutoff_nm` | force-field-derived | Overriding is how a user reproduces a specific published protocol. The default remains per-family (DD-136), so nobody needs to know the right number to get it |

**What was deliberately refused**, and this list matters as much as the one above. `vdw_modifier`, `dispersion_correction`, `rvdw_switch_nm` and the water model stay force-field-controlled: they are a coupled set that is only scientifically consistent when chosen together, and independent user choice invites internally inconsistent setups that `gmx grompp` will not catch. `fourierspacing`, `pme-order`, `ewald-rtol`, `nstlist`, `verlet-buffer-tolerance`, `lincs-order`, `lincs-iter`, `comm-mode`, `nstcomm`, `nstcalcenergy` and `emstep` stay internal — each is auto-tuned, or expert-only with no use case in this system class. DD-137 already made every one of them *reportable*, which is the correct treatment: a reviewer can read what was used without a user being invited to change it. `coulombtype` is never exposed, because anything but PME contradicts the lattice-sum recommendation the same literature makes.

### Behaviour preservation is a tested property, not a claim

Every default above is the value that was previously a literal, and `test_omitting_advanced_reproduces_every_previous_default` asserts them rather than describing them.

Two details carry the guarantee. First, `energy_output_interval_ps` has **no default at all**. Dock2MD has never written `nstenergy`/`nstlog`, so every run to date inherited GROMACS's own defaults; giving the key a Dock2MD default now would silently change the `.edr`/`.log` cadence of every existing configuration. Absent means absent, and the block is only emitted when a value is declared. Second, `compressibility` is rendered through a small formatter, because Python's `repr` writes `4.5e-05` where the template carried `4.5e-5`. GROMACS parses both identically, so this is not correctness — it is the difference between a change that is *provably* behaviour-preserving and one that merely looks like it, and it keeps the pinned template tests meaningful.

### The one genuinely hard decision: who chose the cutoff?

`cutoff_nm` is the only settings key whose **authorship is not fixed**. It normally comes from `ForceFieldPolicy`; with an override it comes from the scientist. DD-137 had just made the derived/user split structural by asking `ForceFieldPolicy` for its own field names — which would now confidently report a user-chosen cutoff as Dock2MD-derived. That is the same misattribution DD-137 fixed, in the opposite direction, and a provenance document that gets authorship wrong is worse than one that omits the field.

The resolution: the protocol objects carry `cutoff_override_nm` — present only when the scientist declared it — and its presence flips the classification. It is deliberately **not** named `cutoff_nm`, for a reason that is not cosmetic: DD-080's engine-neutrality test forbids force-field-*derived* values on `ExecutionPlan`, and that rule stays intact. What lives on the plan is user intent (a distance in nanometres, meaningful to any MD engine); the derived default stays in `ForceFieldPolicy`, where `mdp_generator` looks it up fresh. The override field is internal bookkeeping and is stripped before provenance is written, so no reader ever sees two cutoff-shaped entries to reconcile.

`EMProtocol` gained fields, which required widening a test that asserted its field set was exactly `{"em_nsteps"}`. The invariant that test protects is that **energy minimization carries no integrator concept** — no thermostat, no barostat, no timestep. `emtol` is a minimizer convergence criterion and `cutoff_override_nm` a non-bonded distance; neither implies an integrator. The assertion now states both halves explicitly rather than relying on a field count to imply the rule.

### Configuration surface

`protocol.advanced:` is the one nested mapping the protocol section accepts, and unlike the flat keys around it, **its key set is closed**. Every member maps to exactly one `.mdp` field, so a typo must surface as an error rather than being silently ignored — the failure mode an open key set would produce here is a user believing they changed something they did not. Values must be positive numbers.

The shipped template carries the block with every key commented out and its default visible, which YAML parses as `None`. That resting state must load and mean "no overrides", identical to omitting the block — the same [OFF]-blocks-stay-valid invariant every other template section observes, and it is tested directly.

All six flow into `PROVENANCE.md` automatically, with no rendering changes: they enter the per-stage settings dict, which the authorship split already reports.

Related: DD-136 (the force-field cutoff this can override), DD-137 (the authorship split extended here, and the capture that made refusing the other ~290 keys the right call), DD-080 (engine-neutrality, preserved by the override's naming), DD-063C (the authorship split itself), DD-071 (the solvation precedent of defaults-visible optional keys), DD-127 (the template vocabulary this follows).

