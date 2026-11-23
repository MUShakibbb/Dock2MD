# Corpus-Wide Chemistry-Lever Screen

**Measured 2026-09-01. Read-only on `validation/systems/*`; no MD, no
package changes.**

## Why this exists

A two-arm benchmark comparing chemistry-aware reconstruction against
conventional ligand preparation only measures something if the two routes
actually **produce different chemistry** for the system chosen. If a
conventional route reproduces the reference chemistry exactly, both arms
carry the same molecule and any downstream difference is noise.

This document records which corpus systems have such a difference — a
**chemistry lever** — and which do not. It is the evidence behind
selecting VAL-005, and behind the claim that a non-metal substitute is
not readily available. Without it, the obvious reviewer question — *"why
not benchmark on a system without a metal in the way?"* — has no recorded
answer.

## Scope and coverage limit

Ten systems carry asset directories. Only **four** have both a reference
chemistry file and a docked pose, which is the minimum pair a lever test
needs:

| Tested | Not testable (no reference + pose pair) |
|---|---|
| VAL-002 (3HTB, JZ4) | VAL-010, VAL-011, VAL-012 |
| VAL-004 (1RA2, folate) | VAL-013, VAL-014, VAL-015 |
| VAL-005 (1CIL, ETS) | |
| VAL-006 (1HXW, ritonavir) | |

**Six of ten systems could not be screened.** Every conclusion below is
scoped to the four that could.

## Round 1 — and the error in it

The first screen wrote the docked pose to PDBQT and read it back with
OpenBabel, comparing the result against the reference. It reported a
**stereochemistry lever** on VAL-004 (1 stereocentre) and VAL-006 (4
stereocentres).

**That result was an artifact of the test, not a property of the
pipeline.** The screen wrote an intermediate SDF, and an SDF carries
chirality — so reference stereochemistry leaked into the arm that was
supposed to have lost it. The measurement was of the harness, not the
conventional route.

Recorded rather than deleted, because the corrected result below is only
interpretable against it, and because the failure mode — a screen that
smuggles the reference into the test arm — is one a future screen could
repeat.

## Round 2 — the faithful test

Corrected by merging nonpolar hydrogens **before** conversion, as real
ligand preparation (`prepare_ligand4`, Meeko) does, so the PDBQT genuinely
lacks what a docking engine's output lacks.

| System | Heavy atoms | Stereocentres | Result |
|---|---|---|---|
| VAL-002 (JZ4) | 10 | 0 | no lever |
| VAL-004 (folate) | 32 | 1 | **no lever** |
| VAL-005 (ETS) | 19 | 2 | **no lever** |
| VAL-006 (ritonavir) | 50 | 4 | **no lever** |

**Connectivity, bond order, aromaticity and stereochemistry are
reproduced correctly by the conventional route in all four systems**,
including ritonavir's four stereocentres.

### Why stereochemistry is not a lever

Stereochemistry is encoded in the 3D coordinates. A docked pose carries
those coordinates faithfully — that is the one channel PDBQT preserves
well — so any perception step that assigns stereo from geometry recovers
it. A ligand cannot lose stereochemistry it is still holding in its atom
positions.

This is worth stating plainly because stereo is the intuitive candidate
for a chemistry lever, it is what DD-152 concerns, and it is wrong here.

## Round 3 — where the lever actually is

What geometry **cannot** encode is protonation. Testing a pH-model
assignment (`obabel -p 7`) against the reference:

| System | Reference | Conventional (pH 7) | Lever |
|---|---|---|---|
| VAL-002 (JZ4) | `C9H12O` q=0 | `C9H12O` q=0 | no |
| VAL-004 (folate) | `C19H19N7O6` q=0 | `C19H17N7O6` **q=−2** | **yes** |
| VAL-005 (ETS) | `C10H16N2O4S3` q=0 | `C10H17N2O4S3` **q=+1** | **yes** |
| VAL-006 (ritonavir) | `C37H48N6O5S2` q=0 | same | no |

**The chemistry lever is protonation, and it is present in 2 of the 4
testable systems.**

## Why VAL-004 was rejected despite having a lever

Folate's glutamate tail *is* deprotonated at physiological pH, so the
conventional route's −2 is arguably the more chemically defensible
description, and the neutral CCD reference is the questionable one. A
benchmark built there would be ambiguous about which representation is
correct — and could make the chemistry-aware route look worse.

VAL-005 is the opposite case, which is why it was selected: its
experimentally observed bound state (PDB 6BC9, neutron) differs from
**both** the CCD ideal and every conventional route, and the difference is
anchored to a measurable structural endpoint. See
`docs/VAL-005_REFERENCE_STATE_CURATION.md`.

## What this means for benchmark design

1. **The lever is rare.** Two of four testable systems, and only one of
   those is unambiguous. A chemistry-difference benchmark cannot simply be
   relocated to another corpus system on request.
2. **It is specifically protonation.** Not connectivity, not bond order,
   not aromaticity, not stereochemistry — those survive conventional
   preparation intact on every system tested here.
3. **The unambiguous case requires environment-driven protonation.** The
   VAL-005 lever exists because metal coordination drives a proton
   redistribution that no free-ligand model reproduces. That is also
   precisely why VAL-005 needs a metal model, and therefore why the
   benchmark became blocked — the property that makes the system
   *suitable* is the property that makes it *hard*.
4. **A non-metal substitute is not available from this corpus.** The two
   non-metal systems with the strongest chemistry (ritonavir, 4
   stereocentres; folate, 32 heavy atoms) show no usable lever. Finding
   one elsewhere would require neutron-grade bound-state evidence for a
   non-metal complex, which is rare.

Point 3 is the substantive finding: the conditions that produce a
detectable chemistry lever and the conditions that make a system hard to
simulate are, at least in this corpus, the same conditions.

## Reproduction

Screens were run against `validation/systems/*/reference/*.sdf` and
`validation/systems/*/inputs/docked*.sdf` using RDKit for parsing and
OpenBabel (`dock2md` env) for the conventional-route conversions.
Comparison was on canonical SMILES with explicit protons removed, assigned
stereocentres, and formal charge — never on molecular formula or net
charge alone, for the reason given in the curation record's §4.3.
