# The CHARMM36/CGenFF MD Workflow in Dock2MD

**Scientific equivalence to conventional practice, not an
approximation of it.** This document exists to answer one specific
question directly: when Dock2MD parameterizes a ligand for CHARMM36/
CGenFF-based molecular dynamics, is the result the same thing a
researcher would get by hand through CHARMM-GUI/the CGenFF web
service, or is it a shortcut that trades fidelity for automation? The
answer, evidenced below, is the former — Dock2MD automates the
conventional CGenFF workflow's mechanical steps while deliberately
never touching the one step that is a genuine, unautomatable scientific
judgment call.

Scope note: this document covers the CHARMM36/CGenFF parameterization
and preparation pathway specifically. The AMBER/GAFF2 pathway is
documented separately in `docs/MD_AMBER_GAFF2_WORKFLOW.md`; the
architecture both pathways share (`PreparationEngine`, `ExecutionPolicy`,
`SimulationEngine`, `AnalysisEngine`) is documented in
`docs/MD_ARCHITECTURE.md`; CLI/YAML usage is documented in
`docs/USAGE.md` §8c and is not repeated here.

---

## 1. The conventional workflow this replicates

A researcher preparing a novel small-molecule ligand for CHARMM36/
CGenFF MD by hand today does, roughly, the following:

1. Obtain an academic or licensed account at the CGenFF web service
   (`app.cgenff.com`), or a locally licensed standalone CGenFF binary.
2. Submit the ligand (as `.mol2`) to CGenFF for atom typing and charge
   assignment by analogy to the CGenFF parameter database, receiving
   back a `.str` stream file with assigned parameters and per-parameter
   penalty scores.
3. Manually review high-penalty parameters against CGenFF's own
   guidance before trusting them for production MD.
4. Convert the `.str`/`.mol2` pair into GROMACS-compatible topology
   files — historically via CHARMM-GUI's Ligand Reader & Modeler, or
   via the standalone `cgenff_charmm2gmx.py` conversion script
   (Lemkul-Lab) against a locally available CHARMM36 GROMACS force-field
   port.
5. Manually merge the resulting ligand topology into a receptor
   topology, replace/align coordinates, edit `.top` `#include`/
   `[ molecules ]` entries by hand, and proceed through
   box/solvation/neutralization.

This is the real workflow Dock2MD's CHARMM36/CGenFF pathway automates
— not a redesigned or simplified version of it.

---

## 2. What Dock2MD actually does

`CGenFFBackend` (`src/dock2md/cgenff_backend.py`) is deliberately
`ParameterSource.PROVIDED`-only. It **never submits anything to
ParamChem or the CGenFF web service**, and it never attempts to bypass
step 1–3 above. This is a scope decision made directly for licensing
reasons (§7 below), not a technical limitation — it mirrors an existing
precedent elsewhere in Dock2MD: `GlideEngineAdapter` consumes an
already-produced Schrödinger Glide `.maegz` file without ever executing
the licensed Glide engine itself (DD-063A).

What `CGenFFBackend` does automate is everything from step 4 onward:
given a researcher's own already-obtained `.str`/`.mol2` pair, it runs
the real, unmodified `cgenff_charmm2gmx.py` tool (explicitly the
actively-maintained Lemkul-Lab script, not the deprecated bulk
`charmm2gmx` force-field-port builder, which does not perform per-ligand
conversion at all), handles the real filename/identity hazards that
tool has (§6), and hands the result to `PreparationEngine` for
receptor merge, box construction, solvation, and neutralization — the
same steps a researcher would otherwise perform by hand with `gmx`
directly.

**Real, end-to-end verification (DD-064C/D).** A real novel ligand —
donepezil, PubChem CID 3152, differing from the project's other CID
3152 fixtures only in tertiary-amine protonation state — was submitted
to the actual, live CGenFF web service through a real academic license
the project owner personally obtained (confirmed in real `.err` output:
`"Licensed to: academic user"`, `"License expires: Thu Dec 31 00:00:00
2026"`). The real returned `.str`/`.mol2` was run through the real
`cgenff_charmm2gmx.py` against the project's real
`charmm36-feb2026_cgenff-5.0.ff` local GROMACS force-field port,
producing a topology that passed a real `gmx grompp` validation run
cleanly: zero errors, one unrelated performance note, and **57 atoms**,
exactly matching donepezil's molecular formula (C24H29NO3+). The
tool's own built-in version cross-check passed automatically:
`"Version of CGenFF detected in .../donapezil_Raw.str : 5.0"` matched
`"...forcefield.doc : 5.0"`. This is the same real donepezil ligand and
the same real files carried through Dock2MD's own `CGenFFBackend`
implementation and integration tests — not a separate, idealized
demonstration.

---

## 3. Preserved chemistry

Dock2MD's no-re-perception invariant (DD-063A, DD-063B Invariant 2)
applies here without exception: CGenFF's atom typing, bond-charge-
increment charge assignment, and penalty scoring are never re-derived,
re-guessed, or second-guessed by Dock2MD. `CGenFFBackend.parameterize()`
performs exactly one chemistry-adjacent check on the caller-supplied
`.mol2` — parsing it via RDKit and cross-checking its **heavy-atom
count** (deliberately not the full molecular formula or a canonical
match) against the already-validated `rdkit_mol` object the caller
provides. Heavy-atom count was chosen specifically because it is real,
confirmed behavior that the identical ligand can legitimately appear
with a different protonation state (and therefore a different formal
charge and hydrogen count) across independently-prepared files — the
real donepezil fixture used for verification is exactly this case,
differing from the project's canonical CID 3152 fixture only in
tertiary-amine protonation. A full-formula match would have rejected a
scientifically valid, differently-protonated ligand as if it were a
different compound; heavy-atom count is the correct invariant.

Beyond that single cross-check, CGenFF's own output — atom types,
partial charges, bonded and non-bonded parameters — passes through
unmodified.

---

## 4. Parameter provenance

Two independent version axes are captured verbatim from every real
`.str` file, mirroring a general pattern DD-063B Invariant 3 requires
across every parameterization backend: the CGenFF *program* version and
the CGenFF *force-field* version are separately parsed and recorded,
never conflated into one "version" field. The local force-field port
carries its own separate provenance, read directly from its
`forcefield.doc` file: built with `charmm2gmx v1.0.4.dev2+gfb5404623`,
"Parameters taken from CHARMM36 and CGenFF 5.0."

**Penalty scores are preserved verbatim, never reinterpreted.** CGenFF
reports parameter-quality confidence via penalty scores — an aggregate
`param penalty=`/`charge penalty=` pair per ligand, plus per-parameter
inline penalties on individual bonded terms — and Dock2MD captures all
of them exactly as CGenFF wrote them, into
`NativeLigandParameters.parameter_quality_notes` (per-parameter) and
`backend_run_diagnostics` (aggregate), never converted into a
Dock2MD-invented confidence scale.

This matters because CGenFF's own documentation does not agree with
itself on penalty-score interpretation, and Dock2MD is not in a
position to referee that disagreement. Three independent, real sources
were checked directly (DD-064C), not assumed:

- SilcsBio's usage documentation states a flat rule: penalties above 50
  warrant optimization.
- SilcsBio's Parameter Optimizer documentation instead distinguishes
  dihedral parameters (threshold 50) from general bonded parameters
  (threshold 200).
- The real, generated `.str` header itself states a third, three-tier
  scale: penalties below 10 are "fair"; 10–50 warrant "basic validation
  recommended"; above 50 are described as "poor analogy" and the header
  text uses the word "mandate" for extensive validation/optimization at
  that tier — stronger language than either SilcsBio guidance document.

Dock2MD discloses all three, unreconciled, rather than picking one.
This is DD-063C's Type C validation category applied precisely: a
citation-gated "disclose, never adjudicate" rule for a published,
field-level limitation — and here, the disclosure includes the fact
that the field's own guidance channels disagree with each other, which
is itself the honest state of the evidence.

---

## 5. Coordinate handling

CGenFF's own coordinate output is sourced entirely from the researcher's
pre-obtained `.mol2` file and does not track a docked pose at all —
confirmed directly: giving `CGenFFBackend.parameterize()` a real docked-
pose RDKit molecule as `rdkit_mol` does not change its output
coordinates, which remain whatever the original `.mol2` upload
conformer was. This makes correct coordinate injection just as
necessary for the CGenFF pathway as for GAFF2 — `PreparationEngine`
applies the same backend-neutral, position-and-element-validated
`topology_merge.inject_ligand_coordinates` step regardless of which
parameterization backend produced the topology (see
`docs/MD_ARCHITECTURE.md` §"PreparationEngine" and
`docs/MD_PROBLEMS_SOLVED.md` for the quantified consequence of getting
this step wrong).

---

## 6. Topology generation and validation performed

`CGenFFBackend.to_gromacs_topology()` invokes the real
`cgenff_charmm2gmx.py` subprocess and then handles three real,
non-obvious implementation hazards this tool has — full problem/root-
cause/fix/validation detail for each is in `docs/MD_PROBLEMS_SOLVED.md`
("Parameterization" section); summarized here:

- The tool's own `_ini.pdb` writer silently truncates a `.mol2`
  `MOLECULE` identifier longer than 4 characters, which can break
  cross-file identity against the untruncated `.itp` residue name.
  Dock2MD requires a caller-supplied, pre-validated `resname` instead
  of trusting the raw identifier.
- The tool's output filenames are derived from the `.str`'s own `RESI`
  token, not from any caller-supplied name — which can produce
  filesystem-legal-but-unsafe filenames. Dock2MD locates the tool's raw
  output and renames it to a clean name.
- Renaming the files is not sufficient by itself — the generated
  `.top`'s own `#include`/`[ molecules ]` text still references the
  pre-rename filenames, which fails `gmx grompp` if not rewritten.
  Dock2MD rewrites the `.top` text after the rename.

Every prepared system, regardless of parameterization backend, then
passes through the same real, decisive GROMACS validation gate:
`solvation.validate_with_grompp` — a real `gmx grompp` run against the
fully merged, solvated, and neutralized system. A system that fails
this check never proceeds to simulation.

---

## 6. External components: three separate projects, three separate sources

A CHARMM36/CGenFF run on GROMACS depends on **three distinct external
things**, from two different labs. They are routinely conflated — this
document previously came close to it, and a shipped template comment did
— so they are separated explicitly here.

| Component | What it does | Where it comes from |
|---|---|---|
| **CGenFF / ParamChem** | Assigns the ligand's atom types, charges and parameters; produces the `.str` stream file you supply | MacKerell Lab / SilcsBio (`app.cgenff.com`, free for academic use, account + per-ligand web submission — see §7) |
| **CHARMM36 GROMACS port** | The protein + CGenFF-compatible force-field data, i.e. `force_field.ff_dir` | MacKerell Lab distribution |
| **`cgenff_charmm2gmx`** | Converts the CGenFF `.str`/`.mol2` into GROMACS `.itp`/`.pdb` | **Lemkul Lab** — `https://github.com/Lemkul-Lab/cgenff_charmm2gmx` |

**The converter is not inside the force-field port.** Verified directly
against a real `charmm36-feb2026_cgenff-5.0.ff` distribution, which
contains no `*charmm2gmx*` file at all. It is a separate download: a
small Python project depending on NumPy and NetworkX, whose current
version targets recent Python and keeps `legacy_scripts/`
(`cgenff_charmm2gmx_py2.py`, `_py3_nx1.py`, `_py3_nx2.py`) for older
interpreters and NetworkX versions.

Its history explains the frequent confusion: the script was originally
written at the University of Maryland (E. Prabhu Raman, 2014 — the same
institution as the MacKerell Lab) and has been maintained since 2018 by
Justin Lemkul. The **currently maintained project is the Lemkul Lab
repository**; describing the converter as part of the MacKerell CGenFF
or CHARMM36 distribution is wrong.

### Version compatibility is a real scientific concern, and it is checked

CGenFF stream files carry a version, and so does the force-field port.
Mixing incompatible versions can produce inconsistent energetics without
an obvious error. Two independent checks already run:

- **The converter's own `check_versions()`** compares the CGenFF version
  declared in your `.str` against the version in the force-field
  directory's documentation file, and prints
  `WARNING: CGenFF versions are not equivalent!` on a mismatch. It
  *raises* if it cannot detect a version at all.
- **Dock2MD detects that warning** in the converter's stdout and records
  it in the ligand topology's provenance
  (`exporter_tool_identity` gains "CGenFF version mismatch between .str
  and local FF port"), so a mismatched run is not silently forgotten.

Dock2MD additionally parses the CGenFF **program version** and
**force-field version** out of the `.str` itself and records both in
`backend_run_diagnostics`.

### What is recorded, and what honestly cannot be

The exported topology carries `exporter_identity="cgenff_charmm2gmx"`,
`exporter_tool_identity="Lemkul-Lab/cgenff_charmm2gmx"` and
`exporter_tool_version="unknown"`.

The `"unknown"` is deliberate and correct: **the converter does not
report a version**. Confirmed against the real script — it defines no
`__version__`, prints no version banner, and its `pyproject.toml` carries
a placeholder (`version = "0.1.0"`, `description = "Add your description
here"`) that would be misleading to record as a release identity. A git
commit is obtainable only when the user happens to have cloned it rather
than downloaded a copy, so it cannot be relied on either. Dock2MD records
`"unknown"` rather than inventing a version — see DD-073.

### The converter has no configuration surface

Audited directly: it takes exactly four positional arguments
(`resi_token`, `.mol2`, `.str`, `ff_dir`) and rejects anything else
(`if len(sys.argv) != 5`). There are no flags or options. Dock2MD
therefore hides nothing — there is no additional converter setting that
could be exposed in the YAML.

## 6a. `cgenff_charmm2gmx.py` is external software, not a Dock2MD file (DD-073)

**Dock2MD does not bundle, vendor, or redistribute
`cgenff_charmm2gmx.py`.** It is real, third-party software (Lemkul-Lab)
you obtain yourself, exactly like GROMACS, ACPYPE, or Open Babel — none
of which Dock2MD ships either. Nothing about this workflow changes that
boundary; automating everything *downstream* of your own obtained files
(§2 above) has never meant taking ownership of the tools themselves.

Resolution is identical to every other external tool Dock2MD invokes,
through the same shared `resolve_binary()` policy `gmx`/`acpype`/every
docking-engine binary already uses — no special CGenFF-only resolver
exists:

1. An explicit `force_field.cgenff_charmm2gmx_script` path in your MD
   workflow YAML always wins, on every GROMACS input mode including
   `charmm_gui`/`charmm_gui_split` (DD-251; before it, those two modes
   silently dropped the key). On `engine: openmm` it is refused, because
   OpenMM never runs the converter.
2. Otherwise, `PATH` is searched for a file literally named
   `cgenff_charmm2gmx.py`.
3. If neither resolves, `dock2md md run` fails with a clear, structured
   error naming exactly what was missing — never a raw traceback.

One real, evidenced difference from a standalone binary: this script
does not need its own execute bit set. It is always invoked as
`python cgenff_charmm2gmx.py ...` (an explicit interpreter prefix), so
a plain `git clone`'s default file permissions (not `chmod +x`) already
work — confirmed directly against the real script this project uses.

---

## 7. Limitations, stated candidly

**ParamChem cannot be avoided for novel-ligand chemistry using only
local files, and Dock2MD does not attempt to work around this.**
Confirmed directly during DD-064C's ecosystem investigation: no
freely-installable, local atom-typing/parameter-assignment step exists
for CGenFF. The web app (`app.cgenff.com`) is free for academic use but
requires an account and per-ligand manual web submission; the
standalone CGenFF binary is described as "free-of-charge for
not-for-profit use" on the developer's own page but is obtainable only
by directly emailing SilcsBio for a license — not installable via
`conda` or any package manager, and not something Dock2MD (or an
automated agent acting on a researcher's behalf) can obtain
programmatically.

**This is why no bundled, runnable CGenFF example ships with the
repository.** `examples/protein-ligand-basic/charmm/` is a documented,
step-by-step walkthrough (obtain a CGenFF account → submit the shared
JZ4 ligand's `.mol2` → download the returned `.str` → obtain the
CHARMM36 GROMACS force-field port and `cgenff_charmm2gmx.py` → fill in
`project.yaml.template` with real paths → run identically to the GAFF2
example), not a self-contained example with pre-generated CGenFF
output committed to the repository — because that output is not freely
redistributable. This is a redistribution-licensing constraint on the
*example*, not a capability limitation of Dock2MD's CGenFF support
itself; the same distinction DD-070 insisted on for apo-mode
documentation applies here in the opposite direction: CGenFF/CHARMM36
is fully, identically supported for both complex and apo MD, just as
GAFF2 is, and only the bundled runnable artifact differs for licensing
reasons.

**CGenFF's Parameter Optimizer is explicitly out of scope.** CGenFF
offers a separate tool for refitting poorly-analogized parameters via
real QM dihedral scans (Psi4, MP2/HF-level, LSFitPar refitting).
Dock2MD does not wrap or expose this. Doing so would place Dock2MD
inside force-field parameter *authorship* — generating new parameter
values rather than consuming already-assigned ones — which directly
violates DD-063A's governing invariant that Dock2MD never claims
authority over the scientific validity of force-field parameter
values. A high-penalty parameter is disclosed to the researcher (§4);
optimizing it, if desired, remains the researcher's own action using
CGenFF's own tooling, outside Dock2MD.

---

## 8. Downstream compatibility

The `.itp`/`.top`/`.gro` files `CGenFFBackend` and `PreparationEngine`
produce integrate with the rest of Dock2MD's MD pipeline identically to
the GAFF2 pathway (`docs/MD_ARCHITECTURE.md`), with one CHARMM36-specific
difference applied by `ExecutionPolicy` (DD-066): non-bonded treatment
uses `vdw-modifier=Force-switch`, `rvdw-switch=1.0 nm`, `rvdw` =
`rcoulomb` = 1.2 nm, and `DispCorr=no`, rather than GAFF2/AMBER's
plain-cutoff/`DispCorr=EnerPres` treatment at a 1.0 nm cutoff —
following CHARMM36's own documented convention (Huang & MacKerell,
*J. Comput. Chem.* 2013, 34, 2135–2145), not a Dock2MD-invented
default.

The 1.2 nm cutoff is CHARMM36-specific and, since DD-136, is stated by
`ForceFieldPolicy` per family rather than hardcoded for all of them.
CHARMM's value did not change in that entry — it was the family the
formerly-hardcoded constant happened to be correct for.

---

## Evidence trail

Findings in this document trace to `docs/DESIGN_DECISIONS.md` DD-063A,
DD-063B, DD-063C, DD-064C (CGenFF/CHARMM36 ecosystem investigation),
DD-064D (`CGenFFBackend` implementation), and DD-066 (`ExecutionPolicy`'s
CHARMM36 non-bonded treatment). Implementation-hazard detail is in
`docs/MD_PROBLEMS_SOLVED.md`; the shared pipeline architecture is in
`docs/MD_ARCHITECTURE.md`; the real, documented walkthrough example is
`examples/protein-ligand-basic/charmm/README.md`. External-tool and
licensing claims (CGenFF web-service terms, the standalone binary's
licensing route, `cgenff_charmm2gmx.py`'s authorship and behavior) were
verified directly against primary sources during DD-064C, not assumed
from general familiarity.
