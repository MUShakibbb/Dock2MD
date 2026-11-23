# MD YAML Capability Matrix

A frozen, verified inventory of every configuration key
`src/dock2md/md_workflow_config.py` accepts for `dock2md md run`, what
actually consumes each one downstream, and where each is (or should be)
documented in the four shipped templates.

Informative, not normative. `md_workflow_config.py` is the schema; this
file records what it was measured to do on 2026-08-12. If the two ever
disagree, the code is right and this file is a bug.

The **Template** column was refreshed after the template redesign that
followed this inventory — a density/legibility pass that changed no
schema, no default and no resolved configuration (proven by a
before/after snapshot of all 34 resolved config fields and the full
four-stage execution plan for each of the four templates). Three of the
four gaps recorded under "Findings" were closed by that pass and are
marked as such; the schema-level one remains open.

## Why this exists, and what it is not

This inventory was produced as the second half of a documentation pass
that added four already-implemented, already-schema-validated keys to
the templates (`ligand.resname`, `force_field.offxml` and the OpenFF
family block, and `charmm_gui.ligand_resname`). Those four were found by
auditing the schema against the templates by hand, which raised the
obvious question of how many *others* there were. The answer, below, is
the input to a future template-redesign decision — it is deliberately
not that redesign. No template structure was reorganized in producing
it.

Every "Implemented" claim here was verified by tracing the key from
`load_md_workflow_config` to a real consumer, and the non-obvious ones
were confirmed by loading a config and inspecting the result rather than
by reading alone. Where a claim rests on an observation rather than a
reading, the row says so.

## How to read the columns

**Parser** — whether `md_workflow_config.py` accepts the key, and how
strictly. `closed` means the enclosing section rejects unknown keys, so
a typo is a loud config error. `open` means the section accepts any key
name of the right type, so a typo survives config load. That distinction
is the single most important thing in this document and is discussed
under "Findings" below.

**Implemented** — whether something downstream actually consumes the
value, with the consumer named. A key can be parsed and stored and still
never be read; none currently are, but the column exists so that stays
checkable.

**Template** — where the key appears in the four shipped templates as of
`6bede8e`, which includes this session's four additions. `[OFF]` means
present as a commented, working example.

**Target** — a recommendation for the future redesign pass, not a
current state and not a decision. `—` means "leave where it is."

## DD-167 vocabulary — read this before the tables below

Since DD-167 the shipped templates use `input:` and `force_field:` mode
blocks with real `enabled: true/false` switches. **Every key name in the
tables below is the pre-DD-167 spelling, which still parses forever** —
the new spelling is normalized into it before validation, so one
validation path exists rather than two that can drift. Mixing the two
spellings in one document is a hard error.

| Pre-DD-167 | DD-167 |
|---|---|
| `complex:` | `input.complex.file` |
| `ligand.identifier` / `.reference` / `.resname` / `.chemistry_basis` / `.ligand_source` | the same names under the enabled `input.<mode>` |
| `receptor:` + `ligand.docked_complex` | `input.receptor_and_pose.receptor` + `.pose` |
| `system.mode: apo` + `receptor:` + `system.identifier` | `input.apo` (`enabled`, `receptor`, `identifier`) |
| `charmm_gui.directory` / `.ligand_resname` + `system.identifier` | `input.charmm_gui.directory` / `.ligand_resname` / `.identifier` |
| `force_field.family: GAFF2` + `acpype_bin` | `force_field.gaff2` |
| `force_field.family: OpenFF` + `offxml` | `force_field.openff` |
| `force_field.family: CGenFF` + `str_path`/`mol2_path`/`resname`/`ff_dir` | `force_field.charmm36` + `str`/`mol2`/`resname`/`ff_dir` |
| `force_field.family: CHARMM` + `ff_dir` | `force_field.charmm36` + `ff_dir`, with `input.charmm_gui` enabled |

The last two rows are one block: **`CGenFF` and `CHARMM` were never two
force fields** (identical policy entries; on GROMACS the CHARMM-GUI route
is normalized *into* the CGenFF route). The user picks `charmm36:` and
the provenance route follows from the enabled input mode.

## Top level

| Capability | Parser | Implemented | Template | Target |
|---|---|---|---|---|
| `engine` | closed enum: `gromacs`\|`openmm`, default `gromacs` | yes — `backend_protocols.py` registry dispatch | `md_standard` (live, at default), `md_apo` (live, at default) **(promoted out of `[OFF]` by the UX redesign)** | — |
| `complex` | closed; mutually exclusive with `receptor` | yes — `md_receptor_extraction.py` derives the receptor from it | `md_standard` (live) | — |
| `receptor` | closed; required in apo, alternative in complex | yes — passed to `pdb2gmx` | `md_apo` (live), `md_standard` `[OFF]` | — |
| `metal_site.policy` | closed enum: `refuse`\|`acknowledge`, default `refuse` | yes — `metal_coordination.py`'s gate, consulted only when a **ligand-coordinating** metal site is detected (DD-201) | not in any template — deliberately, since the default is the safe behaviour and the key exists to be found when the refusal names it | — |
| `heteroatoms.policy` | closed enum: `strip`\|`refuse`, default `strip` | yes — `md_receptor_extraction.gate_heteroatoms`, called by both MD orchestrators before the receptor is derived from a complex-only input; `refuse` raises `UnsupportedHeteroatomError` for any non-water heteroatom residue DD-210 would strip (DD-475) | not in any template — deliberately: the default is the behaviour before the key existed, and the key exists to be found in USAGE and the DD-210 log lines | — |
| `steric_clash.policy` | closed enum: `refuse`\|`acknowledge`, default `refuse` | yes — `steric_clash.gate_steric_clash`, called by both MD orchestrators before ligand H-addition/parameterization; `refuse` raises `StericClashError` on heavy-atom overlaps below `0.75 × (r_vdW_lig + r_vdW_prot)` (`acknowledge` logs a warning and records clashes in `structure_triage` under `md run`; DD-498) | not in any template — deliberately, since `refuse` is the safe default and the refusal message names the key | — |
| `system`, `ligand`, `force_field`, `protocol`, `solvation`, `analysis`, `output`, `execution`, `openmm`, `charmm_gui` | closed section names | — | see below | — |

## `system`

| Capability | Parser | Implemented | Template | Target |
|---|---|---|---|---|
| `system.mode` | closed enum: `complex`\|`apo`, default `complex` | yes — `md_run_orchestrator.py`'s top-level branch, and nowhere deeper | `md_apo` (live) | — |
| `system.identifier` | closed; **required** in apo mode *and* in CHARMM-GUI complex mode; **refused** in ordinary complex mode | yes — run identifier throughout | `md_apo` (live); `md_standard` `[OFF]` inside the CHARMM-GUI block **(added by the redesign)** | — |

In ordinary complex mode the run identifier is `ligand.identifier`, and
supplying `system.identifier` there is an explicit error. In a CHARMM-GUI
run there is no `ligand:` section at all, so `system.identifier` becomes
required — observed directly, by loading a CHARMM-GUI config without it
and getting `'system.identifier' must be a non-empty string`.

## `ligand` (complex mode only)

Closed key set. Rejected outright in apo mode, and rejected in
CHARMM-GUI mode along with `receptor`/`complex`.

| Capability | Parser | Implemented | Template | Target |
|---|---|---|---|---|
| `ligand.identifier` | closed, required | yes — ledger/manifest/filenames | `md_standard` | — |
| `ligand.reference` | closed, required | yes — bond orders/charges via `ligand_chemistry_restoration.py` | `md_standard` | — |
| `ligand.docked_complex` | closed; only with `receptor:` | yes — the pre-DD-075 input shape | `md_standard` `[OFF]` | — |
| `ligand.chemistry_basis` | closed, default `reference_chemistry` | yes | `md_standard` (live, at default) | — |
| `ligand.ligand_source` | closed, default `docked` | yes | `md_standard` (live, at default) | — |
| `ligand.resname` | closed, optional | yes — `resolve_ligand_resname`, overrides DD-107 auto-detection | `md_standard`, commented example | — |

### The ligand-resname policy: auto-detect, explicit override always wins

This is a deliberate cross-entry-point capability, not an implementation
detail: DD-105 (detect) → DD-107 (unify detection across
`prepare-complex`/`md run`/`validate-docking`/`--autobox-receptor`) →
DD-109/DD-110 (give that detector an override at each) → DD-122
(complete the coverage) → DD-132 (one owner for the selector grammar).
Omit the key and the ligand residue is detected; supply it and the
supplied value wins, verbatim and unvalidated at that layer.

**The three entry points do NOT share one grammar.** Verified
behaviorally, per entry point, not inferred:

| Entry point | Accepted forms | Why |
|---|---|---|
| `ligand.resname` (YAML) | `JZ4`, `A:JZ4:601`, `JZ4:601` | matched against PDB residue records by `ligand_selector_matches` |
| `--ligand-resname` (Quick MD CLI) | same three | routed into the same `ligand_resname_override` field |
| `charmm_gui.ligand_resname` | **bare name only** | it names a *subdirectory* of the CHARMM-GUI job (`jz4/`), so `A:JZ4:601` matches nothing and falls into the missing-files error |

**Correction to an earlier revision of this document and of
`md_standard.yaml`:** both previously stated that `ligand.resname` takes
"a bare residue name, not `CHAIN:RESNAME:RESNUM`". That is wrong. The
error came from reading `resolve_ligand_resname` returning the value
verbatim and stopping there, instead of following the value on into
`select_ligand_lines` → `ligand_selector_matches`, which is where the
grammar actually lives and which accepts all three forms. The qualified
form is the only one that disambiguates two copies of the same residue
name, so documenting it as invalid steered users away from the form they
would most need. Pinned now by
`test_ligand_resname_accepts_every_form_md_standard_documents` and
`test_charmm_gui_ligand_resname_does_not_share_that_grammar`.

DD-132 is why both halves are tested together: selecting the ligand and
removing it from the derived receptor live in different modules reading
one predicate, and a disagreement there duplicates the ligand silently
rather than failing.

## Input form × force-field family × engine

Derived by loading every combination through the real parser, not copied
from any prior summary. `OK` means the config *loads*; where a
combination is refused later, that is called out, because a late refusal
is a materially worse user experience than an early one.

| Input form | Required keys | GAFF2 | OpenFF | CGenFF | CHARMM |
|---|---|---|---|---|---|
| **1. complex-only** (DD-075, preferred) | `complex:` + `ligand.identifier` + `ligand.reference` | OK | OK | OK¹ | refused |
| **2. receptor + docked pose** | `receptor:` + `ligand.docked_complex` + identifier/reference | OK | OK | OK¹ | refused |
| **3. apo** (DD-070) | `system.mode: apo` + `system.identifier` + `receptor:` | OK | OK | OK² | refused (DD-090) |
| **4. CHARMM-GUI project** (DD-090/DD-099) | `system.identifier` + `charmm_gui.directory` | refused | refused | refused | OK³ |

¹ CGenFF requires all four of `str_path`, `mol2_path`, `resname`,
`ff_dir`. **The config loads under `engine: openmm`, but OpenMM refuses
it later**, in `OpenMMPreparationBackend` — CHARMM `.str`/`.mol2` is not
`SystemGenerator`-consumable input (DD-088). Treat CGenFF as
GROMACS-only; the templates say so.

² Apo CGenFF takes `ff_dir` only — `str_path`/`mol2_path`/`resname` are
rejected, since there is no ligand to parameterize.

³ **`force_field.ff_dir` is engine-split here:** required for
`engine: gromacs`, and *refused as an unknown key* for `engine: openmm`
(openmmforcefields bundles its own `charmm36.xml`). In this form there
is no `receptor:` key at all — the receptor is the job's own
`step1_pdbreader.pdb`. Forms 1/2's `receptor:`/`complex:`/`ligand:` are
all rejected with an explicit message.

Forms 1 and 2 are mutually exclusive and enforced. Apo is YAML-only; the
Quick MD CLI cannot express it.

### There is no "Dock2MD-format complex" requirement

Worth stating explicitly, because both the templates and the feature
overview previously implied otherwise. `md run` accepts **any** pdb
holding a receptor and a ligand — a Dock2MD-generated complex, a
downloaded crystal structure, or another tool's export. Source-traced:

- `_load_docked_mol` resolves a ligand resname *first*, so
  `select_ligand_lines` selects by **residue name**, not by record type.
  The "every `HETATM` is the ligand" branch is never reached from
  `md run`.
- That resname comes from `detect_ligand_residue` (DD-107), which
  excludes waters, standard residues, metal ions and common
  crystallization additives — so a raw PDB entry does not need cleaning
  up first.
- `derive_protein_only_receptor` handles both real record conventions for
  the same reason: `HETATM` (Dock2MD's own reconstructed complexes) and
  plain `ATOM` distinguished by residue name (CHARMM-GUI's
  `step1_pdbreader.pdb`).

The complex is nonetheless **always required**, including in the CGenFF
modes where `.str`/`.mol2` already carry the ligand's chemistry: the pdb
supplies the **pose**, and the `.mol2`'s coordinates are the conformer
submitted to CGenFF, not the docked pose. Dropping it would silently
simulate a different conformer.

### What path forms every MD config path accepts

`_require_path` governs every path key (`ff_dir`, `str`, `mol2`, `file`,
`reference`, `directory`, `err_path`). Probed directly, all four
combinations:

| Form | Accepted? |
|---|---|
| bare relative name (`charmm36-feb2026_cgenff-5.0.ff`) | yes |
| `./`-prefixed relative | yes |
| absolute | yes |
| trailing slash on a directory | yes |
| **glob / wildcard** (`charmm36-*.ff`) | **no** |
| **`~` home expansion** | **no** |
| **`$VAR` / `${VAR}`** | **no** |
| nonexistent path | no — refused at load |

Two consequences worth stating because they are easy to get wrong:

- **A relative path resolves against the YAML file's own directory, not
  the shell's working directory.** So keeping the force-field directory
  beside the config lets a bare name work, from anywhere you invoke it.
- **Templates must never show a wildcard as an example.** An earlier
  revision shipped `ff_dir: /path/to/charmm36-*.ff`, which cannot work —
  a user substituting their own glob gets `does not point to a real file`.
  Pinned by `test_ff_dir_rejects_a_wildcard_and_accepts_a_real_relative_name`.

Everything exists-checks at **load time**, so a wrong path costs a second,
not a stage. GROMACS's own "a `.ff` directory in the working directory is
found automatically" behavior is not what happens here: Dock2MD symlinks
`ff_dir` into the run workspace and passes its `.stem` as `pdb2gmx -ff`,
so the directory is located by that symlink, not by cwd search — which is
why naming it is required and not merely encouraged.

### `cgenff_charmm2gmx_script` — needed, third-party, PATH-resolved

Not shipped by GROMACS, and never bundled or redistributed by Dock2MD; it
is the Lemkul Lab script. The YAML key is **optional** (DD-073) but the
script itself is **required for a real GROMACS CGenFF run**:
`resolve_binary("cgenff_charmm2gmx.py", override=…, require_executable=False)`
takes an explicit override if given, otherwise searches `PATH` via
`shutil.which`.

`require_executable=False` is a deliberate, real-world exception: the
actual script ships with a `#!/usr/bin/env python3` shebang but, in a
normal `git clone`, without the execute bit, and Dock2MD always invokes it
as `[python_bin, script_path, …]` — so demanding `os.access(X_OK)` would
be friction the real file cannot clear. PATH search is unaffected.

If neither PATH nor the key finds it, the run **does not** fail at config
load — it fails inside `CGenFFBackend.to_gromacs_topology`, i.e. during
the parameterization stage, before any solvation or `mdrun`. So a
misconfiguration costs the parameterization step, not a production run,
but it is later than a config-load refusal would be. Making it an eager
check is a candidate improvement, not a defect anyone has decided on.

**Non-obvious: the CHARMM-GUI route on GROMACS needs it too.**
`to_gromacs_topology` is called for `engine == "gromacs"` in the general
branch, and `normalize_charmm_gui_for_gromacs` routes a CHARMM-GUI project
*into* that branch (DD-167). So a user who supplies a complete CHARMM-GUI
job and expects it to be self-contained still needs this third-party
script on GROMACS. The same job on OpenMM does not — that path uses
`prepare_charmm` and openmmforcefields' bundled `charmm36.xml`, never the
converter. Worth stating because nothing in the CHARMM-GUI input mode
hints at a CGenFF dependency.

Who needs it, in full: **CHARMM36 on GROMACS, via either route
(`*_cgenff` input modes or `charmm_gui`)**. Not needed for GAFF2 or
OpenFF on either engine, and not needed for anything on OpenMM.

**Where it comes from, checked rather than assumed.** It is *not* inside
the `ff_dir` port — verified against the real
`charmm36-feb2026_cgenff-5.0.ff` on this machine, which contains no
`*charmm2gmx*` file at all. It is a separate small Python repository
(NumPy + NetworkX; current version targets Python 3.11+ with a
`legacy_scripts/` folder holding `cgenff_charmm2gmx_py2.py`,
`_py3_nx1.py` and `_py3_nx2.py` for older interpreters). Users therefore
*clone* it, which does not put anything on `PATH` — so in practice the
explicit key is the normal case, not the exception.

### Accepted forms for `cgenff_charmm2gmx_script`, and the gaps

`resolve_binary(name, override=…, require_executable=False)`:

| Supplied | Result |
|---|---|
| absolute or relative path to the `.py` file | works (executable bit not required) |
| bare name already on `PATH` | works, but only for the exact string `cgenff_charmm2gmx.py` |
| omitted entirely | `PATH` searched for that exact name |
| **a directory containing the script** | **fails** — the override must be a file |
| **a legacy variant name on `PATH`** (`cgenff_charmm2gmx_py3_nx2.py`) | **fails** — only the canonical name is searched |
| **`~/…` or `$VAR/…`** | **fails** — neither is expanded |

The last three are real friction: the historical MacKerell distribution
used the variant filenames (a copy named `cgenff_charmm2gmx_py3_nx2.py`
exists on this machine), and cloning the current repo gives a directory,
not a `PATH` entry. There is also no CLI flag for this key — it is
YAML-only, unlike `execution.gmx_bin`'s `--gmx-bin`.

Widening this (accept a directory and search it, accept the legacy names,
expand `~`) is a contained, additive improvement, but it touches shared
binary-resolution behavior and so needs its own DD rather than being
folded into a template pass.

### `ligand_name` accepts any 1-4 alphanumeric name

`_VALID_RESNAME_RE` is `^[A-Za-z0-9]{1,4}$`. `LIG` is only the template's
example — `JZ4`, `ETS`, `L01` are equally valid. Because the value is a
**rename target** rather than a lookup key, it need not match the residue
name inside the supplied `.str`/`.mol2`, and a ligand not called `LIG`
does not fail. It is the user's choice by design, deliberately not
inferred (DN-005).

### Documentation discrepancy worth correcting

`Overview of Dock2MD features.docx` states that GAFF2 needs "nothing
beyond a docked pose and a receptor". Read literally that is wrong:
GAFF2 and OpenFF both require `ligand.reference` (verified —
`_require_path`, no optional guard). In context the sentence is
contrasting with CGenFF's "supply your CGenFF output", i.e. it means "no
force-field files", but a reader will take it as "no third file".

Two nearby passages in the same document read minimal because they
describe **different commands**, not `md run`: "nothing but a downloaded
clean crystal complex … no second file needed" is `validate-docking`, and
the `prepare-complex` paragraph is its own entry point. See DN-006 for
why that reference-free path is not available to `md run`.

## `force_field` — four families × two modes

The accepted key set depends on **both** `family` and `system.mode`, and
in one case on `engine`. Each cell is a closed set: a key valid in one
combination is a hard error in another, which is the intended behavior
(it prevents silently configuring work that never happens).

### Complex mode

| Capability | Parser | Implemented | Template | Target |
|---|---|---|---|---|
| `family: GAFF2` | closed | yes — `ACPYPEBackend` | `md_standard` | — |
| `GAFF2.acpype_bin` | closed, optional | yes — binary override | `md_standard` (live as `null`, i.e. unset) **(promoted out of `[OFF]` by the UX redesign)** | — |
| `family: CGenFF` | closed | yes — `CGenFFBackend` | `md_standard` `[OFF]` | — |
| `CGenFF.str_path` / `.mol2_path` / `.resname` / `.ff_dir` | closed, required | yes | `md_standard`, commented example | — |

`CGenFF.resname` is **not** a restatement of the `.str`'s `RESI` token
and does not have to match it. It is the clean 1–4 alphanumeric name
Dock2MD uses *instead*: `cgenff_charmm2gmx.py` names its output from the
raw token, which may be filesystem-unsafe (real case: `pubchem:`,
producing `pubchem:.itp`), and `CGenFFBackend` renames that output to
`resname`. Inferring or verifying it against the `.str` was proposed,
investigated and **rejected** — it would reject files that work today.
See `docs/DESIGN_NOTES.md` DN-005. The `.str`/`.mol2` themselves may come
from either the CGenFF web service or a CHARMM-GUI job.
| `CGenFF.cgenff_charmm2gmx_script` | closed, optional | yes (DD-073) | `md_standard` `[OFF]` | — |
| `CGenFF.err_path` | closed, optional | yes — penalty-score report | `md_standard` `[OFF]` | — |
| `family: OpenFF` | closed | yes — `OpenFFBackend` (DD-081) | `md_standard` `[OFF]` **(added this session)** | — |
| `OpenFF.offxml` | closed, optional; default `openff-2.2.0.offxml` | yes — `md_run_orchestrator._build_backend` | `md_standard` `[OFF]` **(added this session)** | — |
| `family: CHARMM` | closed | yes — CHARMM-GUI project (DD-090/DD-099) | `md_standard` `[OFF]` | — |
| `CHARMM.ff_dir` | closed; **required** for `engine: gromacs`, **refused** for `engine: openmm` | yes | `md_standard` `[OFF]`, with the engine condition stated | — |

### Apo mode

Three families, not four: `family: CHARMM` is refused in apo mode
outright (the CHARMM branch is evaluated before the apo branch and
rejects `mode: apo`). Every ligand-parameterization key is refused,
since there is no ligand to parameterize.

| Capability | Parser | Implemented | Template | Target |
|---|---|---|---|---|
| `family: GAFF2` (`family` only) | closed | yes — receptor force field via `force_field_policy.py` | `md_apo` (live) | — |
| `family: CGenFF` + `ff_dir` | closed; `ff_dir` required | yes | `md_apo` `[OFF]` | — |
| `family: OpenFF` (`family` only) | closed; **`offxml` refused here** | yes — selects amber14sb for the receptor, plus OpenFF's own 0.9 nm cutoff convention | `md_apo` `[OFF]` **(added this session)** | — |
| `family: CHARMM` | **refused in apo mode** | n/a | correctly absent | — |

The apo `offxml` refusal was confirmed directly, not inferred: loading
an apo config carrying it produces `Unknown key(s) ['offxml'] in
'force_field' section`.

## `charmm_gui`

| Capability | Parser | Implemented | Template | Target |
|---|---|---|---|---|
| `charmm_gui.directory` | closed, required with `family: CHARMM` | yes — `resolve_charmm_gui_project` | `md_standard` `[OFF]` | — |
| `charmm_gui.ligand_resname` | closed, optional | yes — `_resolve_ligand_directory_by_resname` (DD-122) | `md_standard` `[OFF]` **(added this session)** | — |

Confirmed behaviorally: a job directory containing two candidate ligand
directories fails auto-detection, and the same job loads cleanly with
`ligand_resname: JZ4`, resolving to `jz4/`.

## `protocol` — flat keys

**The flat `protocol:` key set is open.** The parser checks only that
each value is a number or a string; it never checks the key *name*
against a list. Membership is enforced implicitly downstream, by
`ExecutionPolicy` reading the names it knows via `.get(name, default)`.

The thirteen names actually consumed, plus `version`:

| Capability | Parser | Implemented | Template | Target |
|---|---|---|---|---|
| `em_nsteps` | open (type-checked) | yes — EM step ceiling | `md_standard` | — |
| `timestep_fs` | open | yes | `md_standard`, `md_apo` | — |
| `constraints` | open | yes; coupled to `timestep_fs` (>2.0 fs requires `all-bonds`) | `md_standard`, `md_apo` | — |
| `temperature_k` | open | yes | all four | — |
| `tcoupl` | open | yes | `md_standard`, `md_apo` | — |
| `pressure_bar` / `pcoupl` / `pcoupltype` | open | yes — NPT/production only | `md_standard`, `md_apo` | — |
| `nvt_length_ps` / `npt_length_ps` | open | yes | `md_standard`, `md_apo` | — |
| `production_length_ns` | open | yes | all four | — |
| `trajectory_interval_ps` | open | yes — `nstxout-compressed` | `md_standard`, `md_apo` | — |
| `seed` | open; integer only | yes — `gen-seed`, default sentinel `-1` | `md_standard` `[OFF]`, `md_apo` `[OFF]` | — |
| `version` | **closed enum** `v1`\|`v2`, default `v1`; `v2` requires `engine: gromacs` and complex mode | yes (DD-157) | `md_standard`, `md_charmm` **live at `v1`** (DD-200) | the sole selector; never set to `v2` |

## `protocol.advanced` — closed, six keys (DD-138)

Unlike the flat keys above, this set is closed: a typo is a hard error.
All six are implemented in `ExecutionPolicy`, and all six appear in
`md_standard` as `[OFF]` examples at their real defaults.

| Capability | Parser | Implemented | Template | Target |
|---|---|---|---|---|
| `tau_t_ps`, `tau_p_ps`, `compressibility_bar`, `emtol_kj_mol_nm`, `cutoff_nm` | closed; each must be a positive number | yes | `md_standard` `[OFF]`, `md_apo` `[OFF]` **(added by the redesign)** | — |
| `energy_output_interval_ps` | closed | yes; the one key with **no default** — omitted means GROMACS's own `nstenergy`/`nstlog` | `md_standard` `[OFF]`, `md_apo` `[OFF]` **(added by the redesign)** | — |

Both templates ship `advanced:` as a visible heading with all six keys
commented out. YAML parses that as `None`, not as an empty mapping, and
the loader drops it — so it resolves identically to omitting the block.
That is the one safety invariant from `YAML_DESIGN_PRINCIPLES.md`
principle 4 that this schema actually has (there are no `enabled:`
switches to test), and it is pinned by
`test_advanced_block_with_every_key_commented_is_a_safe_no_op`.

## `protocol.v2` — closed, eight keys (DD-151/DD-157)

Real, implemented and schema-validated. This section previously read
"**stay absent** pending DD-151", written while that campaign was still
running. **That wording is now superseded (DD-200, 2026-08-31).** The
DD-151 campaign has since completed (39/39 runs).

**The campaign has reached no conclusion, in v2's favour or against it, and
nothing here should be read as an adoption decision.** It has not been
evaluated against DD-151's criteria: no comparison of ligand RMSD, contact
occupancy or density and temperature is recorded for any of the five
systems. An earlier version of this paragraph said that only one system
(VAL-004) "cleanly qualifies" and the rest were "mixed"; no data behind
that sentence could be found, so it is withdrawn (DD-200 addendum,
2026-10-03). DD-151's decision rule is untouched and v2's default status
remains undecided.

What changed is narrower and separate: DD-157's `refcoord-scaling = com`
correction was validated (a reproducible restrained-NPT failure in its
absence; reduced restraint-energy instability with it, under controlled
active-restraint diagnostics on all five systems). That is an
equilibration-stage correctness result, **not** evidence of better
biological or trajectory outcomes.

Accordingly, DD-200 exposes the v1/v2 choice in `md_standard.yaml` and
`md_charmm.yaml` as **live, visible YAML** — a `version: v1` selector
with the full eight-key `v2:` block beneath it, at exactly the defaults
the code applies when a key is absent. `md_apo.yaml` deliberately omits
it, because v2 is refused for apo systems.

**`protocol.version` is the sole selector, and the `v2:` block is data,
not a switch.** Its presence does not activate v2: under `version: v1`
it is never read, which is what lets a user prepare a v2 configuration
while still running v1. Shipping it at the code's own defaults means
switching `v1` → `v2` without editing anything runs the standard,
validated v2 protocol, and `version: v2` with no block at all behaves
identically.

`v1` remains the default; no shipped template, CLI default or example
sets `version: v2`, pinned by `test_no_shipped_template_selects_protocol_v2`.
That the block cannot leak into a v1 run is pinned separately, and more
strongly, by `test_editing_the_v2_block_has_no_effect_on_the_v1_execution_plan`,
which sets every v2 key to a wild value and asserts the resolved v1
execution plan is unchanged.

An earlier revision of DD-200 made a `v2:` block without `version: v2` a
hard error. **That refusal was withdrawn**: with the block shipped live
alongside `version: v1`, it would have made Dock2MD's own default
template fail to load. The block's own validation is unaffected and still
runs whenever it is present, regardless of selected version — unknown
keys, wrong types and a non-monotonic release ladder remain hard errors,
each with its own test. The accepted trade is that editing v2 values
while leaving `version: v1` has no effect and raises nothing; the
templates state that dependency directly above the block.

| Capability | Parser | Implemented | Template | Target |
|---|---|---|---|---|
| `opening_force_constant_kj_mol_nm2`, `restraint_release_ks`, `rmsd_tolerance_nm`, `solvent_relax_length_ps`, `thermalize_length_ps`, `density_relax_length_ps`, `restraint_release_window_ps` | closed | yes — `ExecutionPolicy.build_plan_v2` | `md_standard`, `md_charmm` **live, at code defaults** (DD-200) | visible; inert until `version: v2` |
| `stage_sequence` (`6stage_canonical`\|`5stage_fallback`) | closed; enum enforced | **partially** — only `6stage_canonical` is executed; `5stage_fallback` validates and is then ignored | `md_standard`, `md_charmm` **live**, marked not-yet-honoured | **DN-012** — fix or drop from the enum |

## `solvation`

Closed at all three levels (`solvation`, `.box`, `.ions`). Type
validation here; scientific validation in `resolve_solvation_config`.

| Capability | Parser | Implemented | Template | Target |
|---|---|---|---|---|
| `box.type` | closed; enum enforced downstream | yes — `editconf -bt` | `md_standard`, `md_apo` | — |
| `box.distance_nm` | closed | yes | `md_standard`, `md_apo` | — |
| `ions.concentration_m` | closed | yes — `genion -conc` | `md_standard`, `md_apo` | — |
| `ions.positive` / `ions.negative` | closed | yes — `genion -pname`/`-nname` | `md_standard`, `md_apo` | — |
| water model | **not exposed, deliberately** (DD-071) | force-field-owned | documented as a deliberate omission | **keep unexposed** |

## `analysis`

The `analysis:` section itself is closed (`capabilities` is its only
key), but **the capability name list is open at config-load time**.
Unknown names are caught later, by `AnalysisEngine`, which runs after
the MD stages complete.

| Capability | Parser | Implemented | Template | Target |
|---|---|---|---|---|
| the eleven complex-mode defaults (`rmsd`, `rmsf`, `radius_of_gyration`, `sasa`, `interaction_persistence`, `thermodynamics`, `pca`, `covariance`, `dccm`, `ligand_com`, `dssp`) | names unchecked at load | yes | `md_standard` (listed live, at default) | — |
| the eight apo defaults (the above minus `sasa`/`interaction_persistence`/`ligand_com`) | ligand-requiring names **refused at load** in apo mode | yes | `md_apo` (listed live, at default) | — |
| OpenMM defaults (minus `thermodynamics`/`sasa`) | GROMACS-only names **refused at load** when `engine: openmm` (DD-124) | yes | described in prose | — |
| `clustering` | opt-in; name unchecked at load | yes (DD-100) | `md_standard`, `md_apo`: an `[OFF]` list entry **(promoted out of prose by the UX redesign)** | — |
| `mmpbsa` | deferred; raises when requested | no — explicit scope boundary (DD-068) | described in prose | — |
| `clustering`'s `rmsd_cutoff_nm` / `linkage_method` | **not YAML-exposed** — `analysis` accepts `capabilities` only | yes — `AnalysisEngine` keyword arguments | intentionally absent; noted in `md_standard` | internal-only |

Note the asymmetry: an apo run asking for `sasa`, or an OpenMM run
asking for `thermodynamics`, is refused in under a second at config
load. A run asking for `rmsdd` is not.

## `output` and `execution`

| Capability | Parser | Implemented | Template | Target |
|---|---|---|---|---|
| `output.workspace` | closed; only key | yes | all four | — |
| `execution.resume` | closed, default `false` | yes — ledger-based (DD-076/DD-133) | `md_standard`, `md_apo` | — |
| `execution.gmx_bin` | closed, optional | yes | `md_standard`, `md_apo` (live as `null`, i.e. unset) | — |
| `execution.nt` | closed, optional | yes — `mdrun -nt` | `md_standard`, `md_apo` (live as `null`, i.e. unset) | — |
| `execution.replicas` | closed, default `1` | yes (DD-139) | `md_standard`, `md_apo` (live, at default `1`) | — |

All three were promoted out of `[OFF]` comments by the UX redesign, so
the execution surface is scannable without comment archaeology. An
explicit `null` for `gmx_bin`/`nt` resolves exactly as omitting the key
does — proven, not assumed, by `test_execution_written_live_resolves_to_the_omitted_defaults`.
`nt` deliberately ships as `null` rather than this workstation's `8`.

## `openmm`

Closed, six keys, all implemented in `openmm_backend.py`, all ignored
when `engine: gromacs`. All six are documented in `md_standard`;
`md_apo` cross-references that section rather than repeating it.

| Capability | Parser | Implemented | Template | Target |
|---|---|---|---|---|
| `platform`, `friction_per_ps`, `checkpoint_interval_steps`, `state_report_interval_steps`, `small_molecule_forcefield`, `protein_forcefield_files` | closed | yes | `md_standard` `[OFF]` | — |

The UX redesign wanted to ship `openmm:` as a visible heading with its
six keys commented underneath — the shape `protocol.advanced:` uses — so
the section would be scannable rather than one commented block. **It
cannot.** `openmm:`, `analysis:` and `solvation:` are all read through
`_require_mapping`, and YAML parses a heading whose every child is
commented out as `None`, not as an empty mapping, so the bare heading is
a hard config error (`'openmm' must be a mapping`). Only
`protocol.advanced:` is special-cased to tolerate it. This is pinned by
`test_an_empty_optional_section_heading_is_refused_not_a_no_op`, which
will fail — and thereby flag the section as newly eligible to ship
visibly — if that ever changes.

## How the DD-167/DD-168 redesign was proved behavior-neutral

Recorded because the method is reusable and stronger than the per-field
assertions `YAML_DESIGN_PRINCIPLES.md` principle 5 currently describes.
**It belongs in that document as a further principle once its own PR has
landed** — kept here meanwhile rather than editing a file another PR owns.

**Snapshot, don't assert.** Before touching anything, resolve every
shipped template and dump a canonical JSON snapshot of *all* public
fields of the resolved config — enumerated by reflection, not by hand —
plus the complete `ExecutionPolicy.build_plan` output. Redesign. Snapshot
again. Diff. This catches fields nobody remembered to assert, which is
the entire point: a hand-written assertion list can only check what its
author thought of. Normalize away only the temporary-directory prefix in
resolved paths, and nothing else.

**Negative-control the comparator.** A comparator that always reports
"identical" is worse than none, because it manufactures confidence.
Before trusting a pass, mutate the templates deliberately — change a
number, change a count, delete one list entry — and confirm it fails on
each. Only then does a pass mean anything.

**Deliberate changes are reported, not suppressed.** When a redesign
*intends* to change one resolved value, the diff should show exactly that
one line and nothing else, and that line belongs in the commit message
and the DD entry. DD-167's amendment did this for a single identifier
default. Never tune the comparator to hide an intended change: a one-line
diff you can explain is the strongest evidence nothing else moved.

**Run it against the right source tree.** This repository has an editable
install whose `.pth` points at the canonical checkout, so `pytest` or any
snapshot script run from a git worktree silently imports the *canonical*
sources rather than the ones just edited — passing tests that never saw
the change. Set `PYTHONPATH=<worktree>/src` and confirm
`dock2md.__file__` before believing any result obtained in a worktree.

## Findings

Four things surfaced while building this inventory. The three that were
pure template gaps were closed by the redesign pass that followed; the
first one below is a schema-level defect and remains **OPEN**.

**Correction to an earlier revision of this document.** It previously
said the flat-`protocol:` defect could not be fixed because
"`CLAUDE.md` §5 freezes `md_workflow_config.py` while the DD-151 campaign
is live." **That was wrong.** §5 names `mdp_generator.py`, `*.mdp.j2`,
topology and restraint generation, `validation/protocol_identity.py`
(for Protocol v2 purposes), and execution/dispatch/scheduler
infrastructure. The config parser is none of those — DD-167 and DD-168
subsequently edited it. What actually governs changes there is that the
MD YAML is a **closed public config API** (DD-127), so a vocabulary or
validation change needs a claimed `DD-<n>` and permanent backward
compatibility, not a freeze exemption. The flat-`protocol:` fix is
therefore available to whoever wants to claim a DD for it; it stays open
because nobody has, not because it is forbidden.

**OPEN — a typo in a flat `protocol:` key is silent.** This is the most
consequential item here, and it was confirmed by running it rather than
by reading. A config carrying `protocol: temperture_k: 310.0` loads
without complaint, and the resulting plan runs at **300.0 K** — the
default — with the misspelled key dropped on the floor. The user asked
for 310 K, got 300 K, and was told nothing. `protocol.advanced` and
`protocol.v2`, both closed sets, reject the equivalent typo immediately
and loudly. The asymmetry appears to be historical rather than intended:
DD-138's own comment explains that `advanced:` is closed *because* "a
typo would otherwise be silently ignored rather than surfacing as the
mistake it is" — which is precisely what the flat keys still do. Closing
the flat set is a real candidate fix, but it touches
`md_workflow_config.py`, and the thirteen consumed names would need to
be enumerated somewhere they can't drift from `ExecutionPolicy`.

> **RESOLVED 2026-09-27 (DD-249).** The flat `protocol:` keys are now a
> closed set (`_PROTOCOL_FLAT_KEYS`), and `temperture_k` is refused when
> the YAML is read. A source-scanning test pins that set to the keys the
> package actually reads, in both directions. That is the enumeration
> that cannot drift. All 76 committed YAMLs that carry `protocol:`
> already used only these keys.

**OPEN — `family: CGenFF` in apo mode under `engine: openmm` silently
ignores the CHARMM36 choice.** Surfaced while verifying the engine
annotations for the template, and reported rather than fixed
(`openmm_backend.py` is not this task's to change). The config loads
without complaint. But `OpenMMPreparationBackend.prepare_apo` builds its
force field as `ForceField(*self.protein_forcefield_files)` — the
amber14 XMLs — and reads only `water_model` from the receptor policy. So
an apo run declaring `family: CGenFF` under OpenMM is parameterized with
amber14, not CHARMM36, and is told nothing. `ff_dir` is accepted and then
unused on that path.

GAFF2 and OpenFF are unaffected: both legitimately pair the receptor with
amber14sb, so the default XMLs are the right ones. CGenFF is the only
family whose receptor choice the OpenMM apo path cannot honor. Every
existing `prepare_apo` test passes `"GAFF2"`, so nothing covers this.

A user can work around it today by setting
`openmm.protein_forcefield_files` to CHARMM XMLs explicitly. The
templates now annotate CGenFF as GROMACS-only in apo mode rather than
implying support that does not exist. The real fix — refuse the
combination at config load, the way the complex-mode CGenFF/OpenMM
mismatch is refused at preparation — belongs to whoever owns
`openmm_backend.py`/`force_field_policy.py`.

**OPEN — an unknown `analysis.capabilities` name fails late.** It is caught,
but by `AnalysisEngine` after the MD stages finish — so a misspelled
capability costs a full production run before it reports. The
ligand-requiring and GROMACS-only refusals already happen at config
load, in under a second, and explicitly say so in their own comments;
name validation could join them.

**CLOSED — `system.identifier` was undocumented for CHARMM-GUI runs.** A
CHARMM-GUI config has no `ligand:` section, so `system.identifier`
becomes required — but `md_standard`'s CHARMM-GUI block didn't mention
it, and a user following that block alone got a config error. The
redesign added it as a commented example inside the already-`[OFF]`
CHARMM-GUI block, which is the only shape available:
`tests/unit/test_md_templates.py` forbids a *live* `system:` section in
the complex-mode templates.

**CLOSED — `md_apo.yaml` documented neither `protocol.advanced:` nor
`execution.replicas`.** Both work in apo mode exactly as they do in
complex mode. The redesign added both as `[OFF]` examples, which changed
nothing about what the template resolves to. `execution.replicas` has
since been promoted further, to live YAML at its default.

**CLOSED — capabilities that were real but invisible.** The human-UX
redesign pass promoted every capability that could legitimately become
live YAML: `engine`, `execution.replicas`, `execution.gmx_bin`,
`execution.nt`, and `force_field.acpype_bin`. Each was proven to resolve
identically to its omitted form before being written into a template, so
"more visible" never meant "different behavior". `clustering` moved from
prose into an `[OFF]` list entry inside `analysis.capabilities`, and the
capability list itself became one name per line so the analysis surface
is readable by scanning.

**Not a defect, but a real limit on template UX:** the four remaining
alternative-configuration blocks (`openmm:`, the three non-default
force-field families, input shapes 2 and 3) can only ever ship as
commented `[OFF]` blocks. The force-field and input blocks are mutually
exclusive with the live one by definition, and `openmm:` cannot ship as
an empty heading — see the `openmm` section above. The redesign's answer
is presentational rather than structural: each alternative is numbered
and laid out in the same visual shape as the live one, so a reader sees
four force-field families and three input shapes as siblings.
