# Metal-coordination capability audit

**Date:** 2026-09-01
**Scope:** where metal ions enter system preparation, what happens to
metal–ligand coordination along that path, and what the codebase
guarantees about it.
**Method:** read-only. No MD was run. Measurements were re-derived from
completed VAL-005 trajectories and from the deposited 1CIL coordinates.
**Verdict:** this is a real package-level capability gap. It is not
specific to zinc, not specific to VAL-005, and not a reopening of
DD-111.

---

## 1. The claim, restated

Dock2MD presents itself as automating protein–ligand MD system
preparation. For a coordination-dependent metalloprotein it currently
produces a system that passes every check it has, runs to completion,
and cannot represent the ligand–metal coordination that defines the
complex. The finished trajectory looks like a successful result and is
not one.

Nothing in the pipeline notices. That is the gap.

## 2. Independent confirmation of the reported measurement

`docs/VAL-005_REFERENCE_STATE_CURATION.md` §10 (PR #68, branch
`worktree-dd200-template-slim`) reported this failure. Treating that as
a hypothesis rather than a fact, its numbers were re-derived here from
the shipped `.gro`/`.xtc` with an independently written script. GROMACS
2026 writes tpx v138, which MDAnalysis 2.10 cannot parse, so topology
naming came from `production.gro` as that record notes.

Ligand atom identity was established from the ACPYPE `[ bonds ]` table
rather than by eye: in all three runs `N1` is bonded to `S3, H6, H7`
(the sulfonamide nitrogen, the crystal's `N13`) and `N2` to `C4, C9, H8`
(the ethylamino nitrogen, `N14`).

| Run | Zn–N1 mean | min | ≤2.8 Å | ≤3.5 Å | His N within 2.8 Å | all three |
|---|---|---|---|---|---|---|
| `run_output_v1_dd151_replica_05` | 4.204 Å | 3.836 | 0.0% | 0.0% | 2.11 / 3 | 11.9% |
| `run_output_v1` | 4.241 Å | 3.743 | 0.0% | 0.0% | 1.18 / 3 | 5.0% |
| `run_output` | 4.165 Å | 3.966 | 0.0% | 0.0% | 2.61 / 3 | 61.4% |

Every figure reproduces §10.1 exactly. Two additions from this pass:
the occupancy is still **0.0% at a deliberately generous 3.5 Å cutoff**,
so the result does not depend on where the coordination threshold is
drawn; and the minimum distance ever sampled, across all three runs, is
3.743 Å. Against a crystallographic Zn–N13 of 1.947 Å the coordination
is not weak or drifting — it never forms.

His119 is the unstable triad member (11.9% / 6.9% / 66.3% across the
three runs), and in `run_output_v1` His94 also dissociates (10.9%). The
first shell is not held.

## 3. Cause, confirmed at the topology

`pdb2gmx -ff amber14sb -water tip3p` emits the catalytic zinc as a
standalone single-atom moleculetype, verbatim from
`prep/receptor_Ion_chain_A2.itp`:

```
[ moleculetype ]
; Name            nrexcl
Ion_chain_A2        3

[ atoms ]
; residue 262 ZN  rtp ZN   q +2.0
     1 Zn2+_tip3p    262     ZN     ZN      1          2       65.4   ; qtot 2
```

A bare +2 point charge with a 12-6 Lennard-Jones term and no bonded
terms to anything. `system.top`'s `[ molecules ]` lists
`Protein_chain_A`, `Ion_chain_A2`, `ligand`, `SOL`, `CL` as five
mutually unbonded species. Nothing connects the zinc to His94/96/119 or
to the ligand; the site is held by electrostatics and LJ alone.

Two independent conditions must both hold for this model to reproduce
the coordination, and in these runs neither does. The **metal model**
carries no orientational or bonded restraint on the first shell, and the
**ligand protonation** is the neutral CCD-ideal form — `N1` bears two
hydrogens — so the coordinating nitrogen is not anionic and experiences
no net attraction to the cation at all. The established chemistry of
sulfonamide inhibition of carbonic anhydrase is that the sulfonamide
nitrogen binds zinc as the deprotonated sulfonamidate [4][5].

Which of the two conditions dominates is **not** settled here, and this
audit deliberately does not settle it: that is the question
`VAL-005_REFERENCE_STATE_CURATION.md` §4 exists to test, and answering
it from this side would prejudge that benchmark.

## 4. Where metals enter preparation

Metal handling lives in one module, `src/dock2md/md_receptor_extraction.py`,
added by DD-111. `filter_out_ligand_lines` keeps any single-atom `HETATM`
whose residue name is in `constants.METALS` and strips every other
`HETATM`; `derive_protein_only_receptor` wraps it; `complex_preparation.py`
and `validation/phase1/entry_points.py` reuse the same filter. That is
the whole of it.

Alongside the filter sits `scan_metal_ions`, which is the only code in
the package that looks at metal *coordination* at all. It reports, per
preserved ion, an `isolated` flag and a `nearby_residues` list of
residues within 3.0 Å.

**Three properties of that scan are the finding.**

**It cannot see the ligand.** `protein_atoms` is built exclusively from
`ATOM` records. Dock2MD's own reconstructed complexes write the docked
ligand as `HETATM` — its own docstring says so. The ligand is therefore
excluded from the proximity scan by construction. Run against the real
1CIL complex, the scan returns:

```
preserved: [{'residue': 'ZN', 'chain': 'A', 'resnum': '262',
             'nearby_residues': ['HIS119', 'HIS94', 'HIS96'],
             'isolated': False}]
```

The ligand nitrogen at 1.947 Å — the **shortest** contact in the zinc's
coordination sphere, and the one the depositors annotated with an
explicit `LINK` record — does not appear. Dock2MD's only
coordination-aware code, run on the canonical metalloprotein in its own
corpus, reports the three histidines and is silent about the contact
that defines the complex. This is general: it applies to every
metal–ligand coordination in every metalloprotein, because it follows
from which PDB record type the ligand is written as, not from anything
about zinc.

**It gates nothing.** `scan_metal_ions` has exactly one caller,
`filter_out_ligand_lines`, which passes its result to
`_report_metal_scan` for `logger.info`/`logger.warning` and discards it.
No return value reaches a decision. There is no path by which a
coordination observation can refuse, warn a config, or annotate a
manifest.

**The evidence it needs is read, and no one picks it up.** `LINK`
records *are* parsed — by
`receptor_ligand_extraction._find_covalently_linked_keys`, in the
docking-box path. That function records a link only when one side is a
`HETATM` residue and the other a protein `ATOM` residue, so 1CIL's
`LINK ZN ZN A 262   N13 ETS A 263` (HETATM–HETATM) matches neither
pattern and is dropped.

**That filter is correct for that function.** It exists to find
covalently-linked HETATMs so they can be *excluded* from automatic
ligand selection, and a metal–ligand coordination link is not that. The
defect is not a wrong filter — calling this "the LINK parser is broken"
would be inaccurate. The defect is that this is the package's only
`LINK` consumer, so a class of evidence that the parser reads correctly
and legitimately discards for its own purpose is picked up by **no
other consumer at all**. The depositor's explicit machine-readable
statement that the ligand coordinates the metal is present in the
input, is read by the package, and reaches nothing that could act on
it.

## 5. What the codebase guarantees

Nothing, anywhere, checks that coordination survives preparation. What
exists instead is a set of documentation claims that read as though
something does.

`validation/corpus.yaml` records VAL-005's rationale as "catalytic Zn
coordination is not expressible as a standard bond and exposed the
metal-ion MD gap **closed by DD-111**". `docs/VALIDATION_FRAMEWORK.md`
attributes challenge A11, "unusual bond orders (metal coordination,
dative, higher-order)", to the "metal path (DD-111)".
`docs/DESIGN_NOTES.md` refers to "the metalloprotein case Dock2MD
**validated** in VAL-005 under DD-111".
`experiments/VAL-014_AF_CAH2/md_apo_v1.yaml` refers to "the Zn
coordination that **DD-111 validated**".

DD-111 closed a **presence** gap: the zinc surviving receptor processing
rather than being silently stripped. Its own docstring is scrupulous
about this, naming bonded and cationic-dummy models as "open,
unimplemented refinements if a real run shows the ion drifting out of its
coordination geometry". That is precisely the condition §2 has now met.
The prose above has drifted from what DD-111 actually established;
`VAL-005_REFERENCE_STATE_CURATION.md` §10.4 flags the same drift. This
audit is not a reopening of DD-111 — DD-111's own text anticipated this
outcome and scoped itself out of it.

One framework rule looks like it should fire and does not. "Metal ion
present, no parameters → **FAIL**" is conditioned on *missing*
parameters. `Zn2+_tip3p` exists, so the rule is satisfied. There is no
rule for parameters that exist but cannot represent the site, which is
the actual failure mode. NEG-006 has the same shape: its
`expected_failure` is `TOPOLOGY.PARAM_MISSING`.

The tests are consistent with this.
`test_val005_o3_would_fail_a_branch_that_lost_the_zinc` and
`test_val005_receptor_bearing_branches_preserve_the_zinc` both assert at
the level of residue count, heavy-atom count and topology divergence.
**The corpus oracles can detect a zinc that was deleted; they cannot
detect a zinc that cannot coordinate.** A bare point charge and a
correctly modelled metal centre are identical in atom inventory, and
atom inventory is the only level at which the oracles look.

## 6. Assessment

The gap is real and it is a capability gap, not a benchmark
inconvenience. Its severity comes from silence rather than from
inaccuracy: a nonbonded metal model is a legitimate published first cut
and would be a defensible choice if it were a *choice*. Here it is a
default that is never surfaced, never validated, and never falsifiable
by any check the package performs. A user preparing a metalloenzyme gets
a system that runs, completes, and reports success, with no signal
anywhere that the interaction they are studying is absent from the
model.

Silently producing an unusable metalloprotein system is worse than
refusing to produce one.

The remedy is specified in **DD-201 [PROPOSED]**. Its governing
constraint is that no part of it may be zinc-specific or VAL-005-shaped:
the capability is detection, validation and loud refusal, driven by the
deposited coordination evidence and the geometry, for any metal in
`METALS`. VAL-005 then serves as an external validation case for the
capability, never as its motivation.

## 7. Reproduction

The topology claim is a single `cat` of
`run_output_v1_dd151_replica_05/prep/receptor_Ion_chain_A2.itp` under
`<data-root>/experiments/VAL-005_1CIL/`.

The distances were measured with MDAnalysis over `production.gro` +
`production.xtc` (the `.tpr` is tpx v138 and unparseable), selecting
`resname ZN and name ZN` against `resname MOL and name N1`, and against
`(resid 94 and name NE2) or (resid 96 and name NE2) or (resid 119 and
name ND1)`, with `distance_array` under the frame box. GROMACS itself is
at `/usr/local/gromacs/bin/gmx`, not on `PATH`.

The ligand-blind scan is reproduced by calling
`dock2md.md_receptor_extraction.scan_metal_ions` on the lines of
`experiments/VAL-005_1CIL/complex.pdb` and reading the `nearby_residues`
field of the single preserved entry.

## References

[1] Pang YP. *Successful molecular dynamics simulation of two zinc
complexes bridged by a hydroxide in phosphotriesterase using the
cationic dummy atom method.* Proteins 2001;45:183–189.
<https://onlinelibrary.wiley.com/doi/abs/10.1002/prot.1138>

[2] Li P, Merz KM. *Parameterization of highly charged metal ions using
the 12-6-4 LJ-type nonbonded model in explicit water.* J Phys Chem B
2015;119:883–895. <https://pubs.acs.org/doi/10.1021/jp505875v>

[3] Li P, Merz KM. *MCPB.py: A Python based metal center parameter
builder.* J Chem Inf Model 2016;56:599–604.
<https://pubs.acs.org/doi/10.1021/acs.jcim.5b00674>

[4] Sethi KK et al. *Sulfonamide carbonic anhydrase inhibitors: zinc
coordination and tail effects influence inhibitory efficacy and
selectivity for different isoforms.* Inorganica Chim Acta 2017.
<https://www.sciencedirect.com/science/article/abs/pii/S0020169317302086>

[5] Kovalevsky A et al. *"To Be or Not to Be" Protonated: atomic details
of human carbonic anhydrase–clinical drug complexes by neutron
crystallography and simulation.* Structure 2018;26:383–390.e3.
