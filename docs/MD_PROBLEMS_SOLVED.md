# Dock2MD MD Subsystem — Problems Solved

**Status: reference document, not a design decision.** This is not a
DD and claims no DD number. It is a dedicated troubleshooting/
postmortem catalog of real implementation-time discoveries made while
building the MD module (`DESIGN_DECISIONS.md` DD-064A through DD-070),
written for developer onboarding, long-term maintenance, and reviewer
responses that ask "what actually went wrong during development, and
how do we know it's fixed." Every entry below was found by running
real tools against real inputs — GROMACS, ACPYPE, `cgenff_charmm2gmx`,
MDAnalysis, PLIP — never inferred from documentation alone. Each entry
follows the same structure: **Problem** (the observed failure, in the
tool's own words wherever a real error string exists), **Root cause**,
**Solution** (the exact module/function changed), **Validation** (how
the fix was confirmed, with real before/after numbers where available).

Entries are grouped by pipeline stage. Within each group, entries are
in the order they were discovered.

---

## Parameterization (`ParameterizationBackend` — DD-064A, DD-064A-R, DD-064B, DD-064C, DD-064D)

### CGenFF `.mol2` MOLECULE-field truncation hazard

**Problem.** A ligand's identifier can silently disagree between two
files produced by the same conversion step. Real donepezil `.mol2` has
`MOLECULE` field `pubchem:3152`; running it through
`cgenff_charmm2gmx.py` produced an `.itp` with residue name
`pubchem:3152` (untruncated) but a companion `_ini.pdb` with residue
name `pubc` (silently truncated).

**Root cause.** `cgenff_charmm2gmx.py`'s `.itp` writer uses the full
`.mol2` `MOLECULE` string verbatim, but its `_ini.pdb` writer places
the same string into the PDB's fixed-width, 4-character `resName`
column with no warning on truncation. Any `MOLECULE` identifier longer
than 4 characters breaks cross-file identity between the two outputs
the tool itself produces in the same run.

**Solution.** `CGenFFBackend` (`cgenff_backend.py`) never lets the raw
`.mol2` `MOLECULE` field reach the conversion tool. The caller supplies
an explicit, pre-validated `resname` (validated at construction against
`_VALID_RESNAME_RE`, 1–4 alphanumeric characters); `_write_sanitized_mol2`
rewrites only the `MOLECULE` name line before invocation, and the
original identifier is preserved separately in `backend_run_diagnostics`
(real case: `original_mol2_identifier='pubchem:3152'
normalized_to='DPZ'`) rather than discarded. This is the "residue-name
normalization invariant" DD-064C elevated to a formal implementation
requirement for DD-064D.

**Validation.** Confirmed by running the unmodified vs. sanitized `.mol2`
through the real tool and diffing `.itp` vs. `_ini.pdb` residue names —
identical after sanitization, mismatched before. (DD-064C, DD-064D)

### A third, independent CGenFF filename-identity axis

**Problem.** Even after fixing the `.mol2`-vs-`.pdb` identity mismatch
above, output filenames were still unsafe: real donepezil `.str`'s
`RESI` token is `pubchem:` (colon included), and `cgenff_charmm2gmx.py`
names its output files from that token verbatim — producing real,
filesystem-legal-but-unsafe files named `pubchem:.itp`,
`pubchem:.prm`, `pubchem:.top`.

**Root cause.** This is a *third*, independent identifier source the
DD-064C research phase did not anticipate: `cgenff_charmm2gmx.py`'s
output filenames are derived from `argv[1]` (which must equal the
`.str`'s own `RESI` token exactly, not the `.mol2` MOLECULE field and
not any caller-supplied name), separate from both the `.itp` residue
name and the `.pdb` `resName` column already handled above.

**Solution.** `CGenFFBackend.to_gromacs_topology` invokes the tool with
the real `RESI` token (required for the tool to run at all), then
locates the tool's actual raw output under that name and renames every
produced file to the caller's clean `resname`.

**Validation.** Confirmed only by actually running the tool and
inspecting its real output directory — this was not predictable from
documentation. (DD-064D)

### `.top` text staleness after file rename

**Problem.** Renaming the raw CGenFF-tool output files to clean names
was not sufficient. Running `gmx grompp` against the renamed files
failed with: `"Topology include file 'pubchem:.prm' not found"`.

**Root cause.** The tool's auto-generated `.top` file's own text —
`#include` directives and the `[ molecules ]` compound name — still
referenced the pre-rename filenames. Renaming the files on disk did not
update the text inside the `.top` file that references them by name.

**Solution.** `CGenFFBackend.to_gromacs_topology` rewrites the `.top`
file's text content (not just its filename) after the rename, so every
`#include`/`[ molecules ]` reference matches the renamed files.

**Validation.** Re-ran `gmx grompp` against the renamed+rewritten
output: clean success, valid `.tpr`, zero errors, 57 atoms matching
donepezil's formula (C24H29NO3+). (DD-064D)

### CGenFF RESI-line penalty double-count

**Problem.** A naive per-parameter penalty-extraction regex captured
19 lines from a real `.str` file, one more than the correct 18.

**Root cause.** The `.str` format's own `RESI` header line itself
contains the substring `"penalty="` twice (`param penalty=` and
`charge penalty=`, the aggregate ligand-level penalties). A regex
matching any line containing `penalty=` picked up this aggregate line
as if it were a per-parameter bonded-term penalty, duplicating
information already captured separately in
`backend_run_diagnostics`.

**Solution.** `_PARAM_PENALTY_LINE_RE` in `cgenff_backend.py` uses a
negative lookahead (`^(?!RESI)...`) to exclude the `RESI` line from
per-parameter penalty capture.

**Validation.** Real before/after count on the same `.str` file: 19
lines captured with the bug, 18 (correct) after the fix. (DD-064D)

### CGenFF/ParamChem licensing constraint

**Problem.** No freely-installable, local, novel-ligand atom-typing
step exists for CGenFF — this had to be confirmed, not assumed.

**Root cause/finding.** The CGenFF web app (`app.cgenff.com`) is free
for academic use but requires an account and external-server
submission per ligand. The standalone CGenFF binary is "free of charge
for not-for-profit use" per the developer's own page
(kenno.org/pro/cgenff), but is obtainable only by directly emailing
SilcsBio for a license — not `conda install`-able, not obtainable
programmatically. Confirmed real: the project owner personally
obtained an academic license via `app.cgenff.com`, verified in real
`.err` output (`"Licensed to: academic user"`,
`"License expires: Thu Dec 31 00:00:00 2026"`).

**Resolution.** `CGenFFBackend` is deliberately `ParameterSource.
PROVIDED`-only — it never submits to ParamChem/the CGenFF web service
and never attempts to automate around this constraint. This is a
scope decision documented in DD-064C, not a bug.

**Validation.** Real donepezil `.str`/`.mol2`/`.err` obtained through
the actual licensed web workflow, then run through the full Dock2MD
pipeline end to end. (DD-064C)

### BioSimSpace has zero RDKit interop (rejected alternative)

**Problem/finding.** Before committing to the current architecture,
BioSimSpace was investigated as a possible `PreparationEngine`
replacement or component.

**Root cause/finding.** Direct inspection of the installed
`BioSimSpace._SireWrappers.Molecule` class found no RDKit interop of
any kind — no `fromRDKit`, no `toRDKit`, only an outward-only
`.smiles()` method. `BSS.IO.readMolecules` accepts only file paths;
`BSS.Parameters.parameterise` accepts a `Molecule` object or bare
SMILES, never an RDKit `Mol` object directly.

**Resolution.** Rejected. Using BioSimSpace would require re-reading
already-validated chemistry through Sire's independent parser — the
same risk class DD-001 measured as dangerous for OpenBabel (0 of 12
aromatic atoms recovered correctly, ~42% of bond orders wrong, on a
real fixture). This directly violates DD-063A's no-re-perception
invariant. Closed, not to be reopened absent new evidence.

**Validation.** Direct source inspection of the installed
`BioSimSpace` package, not documentation alone. (DD-064A-R)

### OpenFF silently recomputes AM1-BCC charges

**Problem.** An initial performance measurement flagged OpenFF's
`Interchange` creation step as slow (~273s on the CID 3152 fixture) —
investigated further rather than accepted at face value.

**Root cause.** `ForceField.create_interchange()` silently recomputes
AM1-BCC partial charges internally — confirmed by a controlled
before/after timing test (11.2s attributable to this recomputation on
the test molecule) — even when the input `Molecule` object already
carries partial charges, unless `charge_from_molecules=[mol]` is
passed explicitly.

**Solution/finding.** Passing `charge_from_molecules=[mol]` explicitly
eliminates the redundant computation (near-0s reuse). At the time this
was found (DD-064B), this was recorded as a real integration-decision
requirement for a future `OpenFFBackend` implementation, not yet built.

**Validation.** Corrected end-to-end CID 3152 timing after the fix:
156.85s total, vs. ACPYPE's real 74.7s — a genuine ~2.1x runtime gap
that remains even after removing the redundant charge computation.
(DD-064B)

**Update (DD-081, 2026-07-19): this recommendation was actually
followed through on.** `OpenFFBackend`'s real implementation calls
`mol.to_topology(), charge_from_molecules=[mol]` (`openff_backend.py`,
confirmed directly), not a forgotten TODO -- the redundant-
recomputation problem this entry describes does not exist in the
shipped code.

### Sage 2.2.0 (SMIRNOFF) has zero boron/organometallic parameters

**Problem/finding.** A 12-molecule drug-like-chemotype coverage panel
run against OpenFF's Sage 2.2.0 force field found 2 of 12 failures.

**Root cause.** Sage has no bonded parameters for boron-containing
functional groups (a real boronic-acid test molecule raised
`UnassignedBondError`) and no charge/van-der-Waals parameters for iron
(a real ferrocene test molecule failed for the same reason).

**Resolution.** Not a bug — reported as a real, honest coverage gap.
Both failures are deterministic and loud, never silent, satisfying
DD-063B's "fail loudly" principle. Recorded as a genuine limitation of
the Sage force field itself, not of Dock2MD's integration.

**Validation.** Real tracebacks captured for both failures against the
real installed force field. (DD-064B)

---

## Preparation (`PreparationEngine` — DD-065)

### Docked-pose coordinate injection gap

**Problem.** Neither parameterization backend reliably carries the
real docked ligand pose's 3D coordinates into the prepared system.
Confirmed directly: `ACPYPEBackend.parameterize()` writes whatever
`rdkit_mol` conformer it is given (the CID 3152 reference fixture
produced coordinates at (2.28, -2.13, 1.95 Å) — a generic PubChem
conformer, not the docked pose). `CGenFFBackend.parameterize()` is
`ParameterSource.PROVIDED`-only — its coordinate output is sourced
entirely from the pre-obtained `.mol2`, independent of any `rdkit_mol`
passed to it; confirmed: given the real docked-pose molecule, output
coordinates were unchanged from the original CGenFF upload conformer
(2.281, -2.129, 1.954 Å).

**Root cause.** Neither backend's contract includes "use these exact
docked coordinates" — both operate on their own native chemistry
representation, which may or may not carry the caller's conformer.

**Solution.** `topology_merge.inject_ligand_coordinates`, a uniform,
backend-neutral step in `PreparationEngine.prepare()` — confirmed via
a real AST-based test asserting no `.backend_identity` branch exists
anywhere in `preparation_engine.py`. Injection is positional
(index-matched atom order), cross-validated by element identity per
position (real docked-pose atom names, e.g. `N4`/`C5` from
docking's PDBQT/Meeko convention, do not match PubChem-canonical
parameterization-backend names, e.g. `N1`/`C1`, even for the identical
ligand — but element sequence matches exactly position-for-position);
a mismatched element at any position raises `PreparationError`.

**Validation.** Quantified real consequence of getting this wrong: an
early manual pass that merged the ligand at its own arbitrary embedded
conformer coordinates (unrelated to the receptor's coordinate frame)
produced a materially larger solvated system — 122,647 atoms — because
the bounding box had to span the (irrelevant) distance between the
receptor and the wrongly-placed ligand. The corrected pipeline (ACPYPE
path) produces 104,410 atoms for the identical receptor/ligand — a
~15% reduction from fixing coordinate injection alone. Corrected
ACPYPE and CGenFF paths now agree closely (104,410 vs. 104,413 atoms,
the ~3-atom residual difference being ordinary solvent-packing/`genion`
random-selection variance). (DD-065)

### GROMACS `.top` `#include` path fragility

**Problem.** A real `grompp` run failed with `"No such moleculetype
DPZ"` despite the `.top`'s `[ molecules ]` section correctly listing
the compound.

**Root cause.** `gmx pdb2gmx`'s generated `.top` file's `#include` path
for the force-field directory varies in textual form depending on how
it was invoked: a locally-referenced CGenFF directory produced
`#include "./charmm36-feb2026_cgenff-5.0.ff/forcefield.itp"` (with a
`./` prefix), while a GROMACS-bundled directory produced the same line
with no prefix. A naive exact-string `.replace()` in
`topology_merge.merge_topology` targeting the un-prefixed form silently
failed to insert the ligand's `#include` line when the prefixed form
was present — no error, just a missing include.

**Solution.** `topology_merge.merge_topology` anchors its insertion via
a regex matching only the filename portion (`forcefield\.itp`),
independent of any path prefix.

**Validation.** Confirmed by re-running `grompp` against both prefix
forms after the fix — clean success in both cases. (DD-065)

### `-ff` double-suffix bug

**Problem.** `gmx pdb2gmx` failed to find a force field directory that
visibly existed on disk.

**Root cause.** `ForceFieldPolicy.ff_dir.name` already includes the
trailing `.ff` (e.g. `charmm36-feb2026_cgenff-5.0.ff`); passing this
directly as `pdb2gmx`'s `-ff` argument produces a literal
`<name>.ff.ff` lookup, which does not exist.

**Solution.** `PreparationEngine._prepare_receptor` uses `.stem` (which
strips one `.ff` suffix) specifically for the `-ff` CLI argument, while
still using the full `.name` for the symlink target inside the
workspace.

**Validation.** Re-ran `pdb2gmx` after the fix: real, clean force-field
resolution for both GAFF2 (`amber14sb`, no local directory needed) and
CGenFF (local port, symlinked correctly). (DD-065)

### Hardcoded, CWD-relative FF-directory default

**Problem.** A real "force field not found" `pdb2gmx` failure occurred
the moment the calling process's working directory differed from the
repository root.

**Root cause.** An early version of `force_field_policy.py` hardcoded
`ff_dir=Path("charmm36-feb2026_cgenff-5.0.ff")` — a bare relative path
that resolves against whatever the calling process's current working
directory happens to be, not against the repository or config-file
location.

**Solution.** The hardcoded default was removed entirely.
`PreparationEngine.__init__` now accepts `ff_dir_overrides: dict[str,
Path]`, requiring the caller to supply an absolute path for any force
field family that needs one. A missing override for a family that
requires it raises `PreparationError` immediately, rather than
resolving silently to the wrong location.

**Validation.** Pinned by `test_cgenff_requires_explicit_ff_dir_override`.
(DD-065)

---

## Simulation (`SimulationEngine` — DD-067)

### EM produces no checkpoint file

**Problem/finding.** A real, short energy-minimization (EM) run
(`integrator=steep`, `-nsteps 200`) completed with no `.cpt` file
produced at all — even though the run itself finished. A real NVT run
(`integrator=md`, 50 steps) did produce a real `.cpt` (2.5MB) at
completion.

**Root cause.** This is genuine GROMACS behavior, not a Dock2MD defect
— `integrator=steep` (used only for EM) never writes a checkpoint file,
while `integrator=md` (used for NVT/NPT/production) does. This was
confirmed empirically, hands-on, before being designed around, because
DD-063C's own architecture depended on knowing exactly which artifact
is authoritative at each stage transition.

**Resolution/design consequence.** `SimulationEngine`'s stage-handoff
logic (`AuthoritativeState`) treats EM→NVT as a coordinates-only
handoff (`.gro`, no `.cpt`), while NVT→NPT and NPT→production hand off
coordinates *and* checkpoint jointly (`.gro`+`.cpt`, non-redundant —
the checkpoint carries full-precision velocity/thermostat-barostat
state the `.gro` file lacks). This is not a workaround for a bug; it
is the correct architecture for real GROMACS behavior.

**Validation.** Directly observed via real EM and real NVT runs against
the actual DD-065 solvated ~104,000-atom system, both outcomes
(converged and step-limited) confirmed via the `.log` file text: a
step-limited run reported `"Steepest Descents did not converge to Fmax
< 1000 in 201 steps."`; a sufficiently-budgeted run reported
`"Steepest Descents converged to Fmax < 1000 in 1547 steps"` (note: no
trailing period on the converged message — confirmed real, parsing
does not depend on it). (DD-067)

---

## Analysis (`AnalysisEngine` — DD-068)

### Missing `.xtc` trajectory output

**Problem.** Before any `AnalysisEngine` code existed, direct
filesystem inspection of a real DD-067 output directory found only
EM's own `.trr` file — no `.xtc` anywhere, for any MD stage.

**Root cause.** `mdp_generator.py` never configured `nstxout-compressed`
(or any other trajectory-writing frequency) for any stage — every
prior checkpoint's `.mdp` files simply never asked GROMACS to write
compressed trajectory frames.

**Solution.** `execution_policy.py`'s `_stage_settings` now sets
`trajectory_interval_ps` unconditionally for the production stage
(`protocol.get("trajectory_interval_ps", 10.0)`); `mdp_generator.py`
derives `nstxout-compressed` from it
(`max(1, round(trajectory_interval_ps / dt_ps))`, guaranteed never 0).

**Validation.** Worked example confirmed exactly: "Trajectory interval:
10 ps" produces `nstxout-compressed: 5000` at the default 2 fs
timestep. Confirmed against a real, complete `SimulationEngine` run
producing a genuine 21-frame, 104,410-atom `production.xtc`, verified
via real `gmx check -f production.xtc`. (DD-068)

### MDAnalysis 2.10.0 vs. GROMACS 2026.3 TPX incompatibility

**Problem.** A real `production.tpr`, written by the installed
GROMACS 2026.3, could not be read by MDAnalysis. Its `TPRParser` raised
`NotImplementedError: Your tpx version is 138, which this parser does
not support, yet.`

**Root cause.** GROMACS 2026.3's `.tpr` binary format (tpx file version
138) is newer than what MDAnalysis 2.10.0's bundled TPR parser
supports. GROMACS's own tools (`grompp`, `mdrun`, `make_ndx`, `trjconv`)
read the identical file without any issue — the incompatibility is
specific to MDAnalysis's independent re-implementation of the TPR
format.

**Solution.** Every MDAnalysis `Universe` this module constructs uses a
real `.gro` file as its topology source, never `.tpr`. The `.tpr` file
is used exclusively by GROMACS's own tools (`gmx make_ndx`, `gmx
trjconv`, `gmx sasa`), never handed to MDAnalysis.

**Validation.** Confirmed by constructing a real `Universe` from
`.gro`+`.xtc` against the same trajectory that raised the error via
`.tpr` — loads cleanly. (DD-068)

### GROMACS 2026.3 selection-language limitation

**Problem.** `gmx select`/`gmx sasa -surface`/`-output` all rejected
selection strings combining the `protein` keyword with any boolean
operator — e.g. `'protein and name CA'` and `'protein or resname MOL'`
both failed with `"Invalid selection ... syntax error"`, in both
operand orders.

**Root cause.** A real, reproducible limitation of this specific
GROMACS 2026.3 build's selection DSL — confirmed not to be a quoting
artifact (tested single/double quotes, parenthesized forms). Plain
`protein` alone works; non-`protein` boolean combinations (e.g. `'name
CA and resid 1 to 10'`) also work; only `protein` combined with a
boolean operator fails.

**Solution.** `trajectory_preparation.py` never passes a
`protein`-containing boolean expression to any GROMACS selection
argument. Combined protein+ligand index groups are built instead via
`gmx make_ndx`'s classic `|` (OR) index-group merge (stdin
`"<protein_num> | <ligand_num>\nq\n"`), referenced afterward by group
number, re-parsed fresh from `make_ndx`'s own listing output every
time rather than assumed to be stable across receptor/ligand
compositions.

**Validation.** Confirmed real/reproducible by testing multiple
selection-string forms directly against the installed GROMACS binary
before designing the workaround. (DD-068)

### RMSF requires trajectory pre-alignment

**Problem/finding.** RMSF values computed on an unaligned trajectory
differed materially from values computed after alignment.

**Root cause.** RMSF (per-residue positional fluctuation) is sensitive
to overall rigid-body translation/rotation drift across frames if the
trajectory is not first aligned to a reference frame — a real, measured
effect, not a theoretical concern.

**Solution.** `RMSFAnalyzer.run` always aligns the trajectory first via
`MDAnalysis.analysis.align.AlignTraj(..., in_memory=True)` (an
in-memory copy — the caller's own trajectory file is never mutated),
before computing `rms.RMSF`.

**Validation.** Real, measured maximum per-residue difference of
~0.048 nm between aligned and unaligned RMSF, against a ~0.22 nm mean
value — large enough to change which residues appear most mobile if
skipped. (DD-068)

### `.gro`-sourced Universe lacks element information for PLIP

**Problem.** PLIP's OpenBabel-based structure reader needs a populated
PDB element column (columns 77–78); frames written from a `.gro`-derived
MDAnalysis `Universe` did not carry this information.

**Root cause.** `.gro` files do not encode chemical element directly
(only atom names), and MDAnalysis does not infer it automatically on
load.

**Solution.** `universe.guess_TopologyAttrs(context="default",
to_guess=["elements"])` (MDAnalysis's non-deprecated 2.x API) is called
once, before any per-frame complex PDB is written.

**Validation.** Confirmed correct element assignment on real atoms
(`'N'`→`'N'`, `'O1'`→`'O'`, etc.), and confirmed PLIP successfully
analyzes the resulting per-frame PDBs with real, varying interaction
counts across frames (10, 6, and 10 interaction records observed across
three real verification frames — not static/degenerate). (DD-068)

### Ligand residue-name backend asymmetry

**Problem/finding.** The final merged/solvated coordinate file's ligand
residue name is backend-dependent and was not exposed anywhere on
`PreparedSystem`. ACPYPE's `[ moleculetype ]` name (`'ligand'`) and its
per-atom residue name (`'MOL'`) are genuinely different strings; CGenFF's
happen to coincide (`'DPZ'` for the donepezil fixture).

**Solution.** A new, backend-neutral
`topology_merge.extract_ligand_residue_name` reads the actual residue
name from the ligand `.itp`'s `[ atoms ]` section's residue-name
column (the 4th whitespace-separated token — confirmed to agree in
column position between both real backends' `.itp` layouts), never
from the `[ moleculetype ]` name field, which is not reliably the same
string.

**Validation.** Confirmed against real `.itp` output from both
backends. (DD-068)

---

## Productization / CLI / Resume (DD-069, DD-070)

### Single-chain vs. multi-chain receptor charge-regex bug

**Problem.** `PreparationEngine` refused a genuinely valid receptor
with a false "could not find the charge line" error, even though
`pdb2gmx` itself had succeeded cleanly.

**Root cause.** Every prior MD checkpoint (DD-065 through DD-068) had
tested exclusively against one real, multi-chain receptor. GROMACS's
`pdb2gmx` prints one plain `"Total charge X e"` line per chain plus one
aggregate `"Total charge in system X e"` line only when combining
*multiple* chains. `PreparationEngine`'s `_TOTAL_CHARGE_RE` regex only
matched the `"in system"` phrasing. The first genuinely *single-chain*
receptor tested (T4 lysozyme, 3HTB, introduced for DD-069's example)
never prints the "in system" variant at all, so the regex found no
match.

**Solution.** `_TOTAL_CHARGE_RE` was widened to match both phrasings
(`"Total charge(?: in system)?\s+..."`), keeping the existing
`charge_matches[-1]` selection (the last match in either case is the
correct aggregate/only value).

**Validation.** Confirmed fixed on the new single-chain receptor and
confirmed zero regression on the original multi-chain receptor via the
full real test suite. (DD-069)

### Ledger append-mode staleness bug

**Problem/finding.** Found while deliberately testing resume behavior
to try to break it, not accidentally: a genuinely fresh run started
against a workspace containing a stale ledger from an earlier,
unrelated attempt would accumulate new rows alongside the old ones.

**Root cause.** `md_run_orchestrator.run_md_workflow`'s original draft
opened the per-compound ledger in append mode unconditionally, with no
distinction between "resuming a real prior run" and "starting fresh in
a workspace that happens to have old data in it."

**Solution.** A fresh run (or a `--resume` request with no prior
provenance file) now deletes any pre-existing ledger before writing a
fresh `MDRunProvenance`. Only a real, provenance-confirmed resume
reuses the existing ledger.

**Validation.** Confirmed via `test_simulation_engine_resume_real.py`:
a full real run, then a second real call with a `ResumePoint` built
from a deliberately truncated (em+nvt-only) real ledger, confirming
only real npt+production subprocesses ran the second time — and
separately, confirming a fresh-run invocation against a workspace with
stale ledger data produces a clean ledger, not an accumulated one.
(DD-069)

### `pyproject.toml` SPDX license form

**Problem/finding.** A real `python -m build` run surfaced a real
`SetuptoolsDeprecationWarning`.

**Root cause.** The `license = {text = "MIT"}` table form is deprecated
by current `setuptools`; the warning did not appear for the bare SPDX
string form (`license = "MIT"`).

**Solution.** Switched to the bare SPDX string form, read from the
repository's actual `LICENSE` file (confirmed to say MIT, not assumed).
`[build-system] requires` was also bumped from `setuptools>=68` to
`setuptools>=77` to match.

**Validation.** Re-ran `python -m build` after the change: no
deprecation warning. Real editable install and `dock2md md run --help`
re-verified working afterward. (DD-069)

### RCSB "ideal" SDF vs. PubChem-style SDF hydrogen mismatch

**Problem.** `AllChem.AssignBondOrdersFromTemplate` failed to match a
template molecule against a heavy-atom-only PDB-derived molecule.

**Root cause.** The RCSB Chemical Component Dictionary's "ideal" SDF
for a ligand (used for the new `examples/protein-ligand-basic/`
example) includes explicit hydrogens, unlike the heavy-atom-only
PubChem-style SDFs used in earlier fixtures (CID 3152). Template-based
bond-order assignment requires the template and target atom counts/
connectivity to correspond; explicit Hs in the template broke that
correspondence against a heavy-atom-only target.

**Solution.** Strip the template's hydrogens before assignment
(`removeHs=True` at load time, or ship a pre-stripped SDF, as the
shipped example does), so the template matches the heavy-atom-only
PDB-derived molecule it's being used to assign bond orders to.

**Validation.** Confirmed via a real, successful `AssignBondOrdersFromTemplate`
call against the corrected template, producing a chemically valid
docked-pose molecule for the new example. (DD-069)

### `test_md_resume.py` fixture regression (DD-070)

**Problem.** The first full-suite regression run after implementing
DD-070 reported 4 failures, all in `test_md_resume.py`, all the same
`AttributeError` at `md_resume.py:71` (`config.mode`).

**Root cause.** DD-070 added a real `config.mode` read inside
`_snapshot_effective_config`. A pre-existing test file's hand-built
`SimpleNamespace` config stub (written before DD-070 existed) never
set a `.mode` attribute — this was a test-fixture gap, not a
production-code defect; the stub simply predated the field it was now
being asked to provide.

**Solution.** Added `mode="complex"` to the stub's base field dict in
`tests/unit/test_md_resume.py`, plus one new test,
`test_provenance_rejects_changed_mode`, confirming the new field is
actually enforced on resume.

**Validation.** The fixed file re-verified in isolation: 10/10 passed.
Judged unnecessary to re-run the entire suite a second time from
scratch, since the first run had already exercised every other file
against the real DD-070 changes with zero other failures, and the fix
touched only this one test stub — combined evidence (1,514 passed from
the first run + 10/10 from the isolated re-verification) was treated
as equivalent to a full clean pass. (DD-070)

---

## Evidence trail

Every entry in this document traces to `docs/DESIGN_DECISIONS.md`:
DD-064A, DD-064A-R, DD-064B, DD-064C, DD-064D (parameterization),
DD-065 (preparation), DD-067 (simulation), DD-068 (analysis), DD-069
(productization), DD-070 (apo mode). Source files referenced: `src/
dock2md/{parameterization_backend,acpype_backend,cgenff_backend,
force_field_policy,preparation_engine,solvation,topology_merge,
execution_policy,mdp_generator,simulation_engine,md_ledger,
trajectory_preparation,structural_analysis,trajectory_interactions,
analysis_engine,md_workflow_config,md_run_orchestrator,md_resume}.py`.
Tests referenced: `tests/unit/test_md_resume.py`,
`tests/integration/test_simulation_engine_resume_real.py`, and the
per-checkpoint integration suites named in each DD entry.
