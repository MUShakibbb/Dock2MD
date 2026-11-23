# Docking-path refusals, and which belong in the MD path

**Written 2026-09-03 against `origin/main` @ `a3a8028`, verified in
source.** This is the inventory `MD_PATH_SUPPORT_GAPS.md` §8 explicitly
declined to take:

> This audit did **not** enumerate every refusal in the docking path
> […] And no attempt was made to determine which docking-path refusals
> *should* apply to the MD path; that is a scientific scope decision,
> not an inventory question.

The inventory is an inventory question and is answered here. The scope
decision is not, and is **not** taken here — each row carries a
recommendation for the project owner, nothing more. Nothing in this
document is implemented.

## Why this document exists before G1 does

G1 ("no scientific validation of ligand chemistry in the MD path") reads
like a feature. It is not. G1 *is* the scope decision: there is no way to
implement "validate MD ligand chemistry" without first answering which
chemistry Dock2MD refuses to simulate. Writing a checker before that
answer would be inventing the policy in code, which is precisely the
patch-per-symptom failure §1 warns against.

So this document is G1's prerequisite, not its implementation.

## The asymmetry, quantified

`MD_PATH_SUPPORT_GAPS.md` §1 establishes the asymmetry from one verified
case. Widening the search confirms it and gives a size.

Dock2MD's chemistry refusals are concentrated in two modules, both
reached from the docking preparation path:

- `ligand_preparer.py` — the DD-039…DD-045/DD-047 policy block, which the
  module's own header states as a numbered contract.
- `receptor_ligand_extraction.py` — DD-054D's co-crystallized-ligand
  detector, with the covalent/coordinate-link, multi-MODEL and altLoc
  exclusions.

The MD path reaches **one** of these, and only conditionally:
`ligand_chemistry_restoration.detect_ligand_residue` delegates to
`receptor_ligand_extraction.identify_receptor_bound_ligand` (DD-107), so
a complex whose ligand is **auto-detected** does inherit the covalent and
multi-MODEL exclusions. `ligand_preparer.py` is not reached from the MD
path at all — a repository-wide search for
`_has_bonded_disallowed_metal` finds three references, all inside
`ligand_preparer.py` itself.

Corroborating this directly, `md_run_orchestrator.py:477` says so in its
own comment, about a different defect:

> GAFF2/CGenFF tolerated this silently (**no valence check exists
> anywhere in this pipeline**)

## The inventory

Each row: the refusal, where it lives, whether the MD path reaches it
today, and a recommendation.

| # | Refusal | DD | Reached by MD path? | Recommendation |
|---|---|---|---|---|
| R1 | Bonded transition/post-transition metal in the ligand — UFF is not a defensible fallback for coordination chemistry | DD-040 | **No** | **Refuse.** Strongest candidate. |
| R2 | No MMFF94 *or* UFF parameters for the chemistry | DD-040 | **No** | Not directly portable — see below. |
| R3 | Disconnected fragments (salt) rejected unless `allow_salts=True` | DD-045 | **No** | **Refuse.** |
| R4 | Unspecified stereocentre resolved arbitrarily during embedding is flagged, never silently accepted | DD-041/DD-045 | **No** | **Record**, do not refuse. |
| R5 | Bare ligand PDBQT with no `REMARK SMILES` and no companion chemistry file | DD-043 | n/a | Not applicable — MD takes no PDBQT. |
| R6 | No silent auto-desalting / auto-neutralization / duplicate-identity merging | DD-045 | **No** | **Refuse** on silent neutralization. |
| R7 | Ligand covalently/coordinately LINK/CONECT-bonded to the protein | DD-054D | **Partly** — auto-detect only; explicit `ligand.resname` bypasses it | **Closed — DD-212.** |
| R8 | Multi-MODEL / altLoc structures | DD-054D | **Partly** — same bypass | **Closed — DD-212.** |
| R9 | Ligand-coordinating metal the ion model cannot represent | DD-201 | **Yes** — MD-native | Already correct. The model. |
| R10 | Cofactor stripped from the receptor | DD-210 | Recorded, not refused | **Open question.** |

### Notes on the rows that are not simple ports

**R2 is not portable as written.** It refuses when RDKit has no MMFF94 or
UFF parameters — a question about RDKit's conformer generator, which the
MD path does not use. Its MD analogue is a real question with a different
answer: does the *MD* force field (GAFF2 / CGenFF / OpenFF) have
parameters for this chemistry? That check exists in each backend already
and mostly fails loudly on its own. The right MD-path row is not R2 but
"boron / silicon / selenium / unusual valence", which G1 names and which
**no** current refusal covers in either path.

**R7 and R8 are the interesting rows, and taking this inventory
verified them.** They are the two the MD path *partly* inherits, and the
partiality is the defect. `ligand_chemistry_restoration.
resolve_ligand_resname` returns an explicit `ligand.resname` — in its own
docstring's words — "unchanged and **unvalidated** here", and only its
`else` branch reaches the detector that carries DD-054D's covalent,
multi-MODEL and altLoc exclusions.

So the safer-looking action — naming your ligand explicitly — silently
disables the only scientific refusals the MD path inherits at all. The
docking path decided this same question the other way, refusing a
covalent ligand "even when explicitly selected"
(`receptor_ligand_extraction.py:503-511`).

**Filed and fixed as DD-212.** It also upgrades
`MD_PATH_SUPPORT_GAPS.md` §3's first `[unverified]` item to verified.

R7/R8 are implementable while R1/R3/R6 are not, and the distinction is
worth stating: DD-054D's refusal is an **existing owner-approved
decision that the MD path fails to reach**, so restoring it creates no
new policy. R1/R3/R6 would be new policy, and stay proposals.

The fix does *not* route explicit resnames through auto-detection — that
would break CHARMM-GUI complex input, whose ligand is written as `ATOM`
records the HETATM-based detector cannot see. It applies the structural
exclusions to the selected residue instead. See DD-212 §5.

**R4 is the row where a grade and a requirement diverge.** An
arbitrarily-assigned stereocentre should be *recorded* — it is a fact
about provenance. Refusing would block legitimate work, because the MD
path is routinely handed a docked pose whose stereochemistry the docking
run already fixed. Safe default for a *requirement* is to refuse on
missing data; safe default for a *grade* is not to award it. This is a
grade.

## Recommended shape, if the owner accepts the scope

One placement, not ten. The refusals that belong in the MD path are
predicates on the ligand molecule after `_load_docked_mol` and before
`backend.parameterize` — a single point that every MD entry point passes
through, complex mode and CHARMM-GUI mode alike.

That is deliberately the same shape DD-201 chose for the metal gate
(a gate in the orchestrator, not inside the shared line filter) and the
same shape DD-210 chose for the triage record (one record, one builder,
one place). A fourth similar guard written inline would be the signal
§1 says to stop at.

The one thing to avoid: importing `ligand_preparer.py`'s policy wholesale.
Its contract is written for *docking* preparation, where Dock2MD builds
the conformer itself. The MD path receives a pose it did not generate,
and several rows above (R2, R5, and arguably R4) do not survive the
translation. Porting the module would import the docking path's
assumptions along with its refusals.

## What this document does not do

It does not decide R1, R3 or R6. Each would be new refusal policy,
changing behaviour for existing users and potentially for corpus systems
that currently build. Under `CLAUDE.md` §5 and the project's own
scientific-gate lane, that is the owner's call.

R7 and R8 were closed (DD-212) on the narrower ground that DD-054D
already decided them and the MD path simply was not reaching that
decision.

It also does not claim completeness. Two modules were read in full and
the repository was searched for call sites; a third refusal path may
exist that neither found.
