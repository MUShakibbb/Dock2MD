# Zn²⁺ model audit — literature only

> **Wording note (2026-10-31).** Where this document says "pre-registered" or "pre-registration", read "pre-specified": the design was fixed in a version-controlled file before its data, but the repository was private, so no public, independently timestamped record exists. The word is kept as the record of what was written. See the standing note in the evidence map of `docs/evidence/EVIDENCE_LEDGER_part4.md`.

**Date:** 2026-09-01. **No implementation. No MD. No compute of any kind.**

**Governing decision:** DD-201 §9.
**Acceptance criteria:** `ZN_MODEL_ACCEPTANCE_CRITERIA.md`, committed at
`c0c3cd7` **before this document was begun** and before any candidate was
assessed. Nothing below may be used to justify amending it.

**What this document does:** assesses the three candidate model classes
on scientific validity, compatibility with the actual GROMACS/ACPYPE
workflow, reproducibility, and implementation burden — and narrows the
set that goes forward to the S1/S2 screens. **It does not select a
model.** Selection happens after screening and a pilot, against the
pre-registered criteria, and only if a candidate passes them.

---

## 1. Method

Literature search across Consensus (Semantic Scholar / PubMed / Scopus /
arXiv) and the open web. Publisher full text was blocked for several key
papers (Wiley, ACS, bioRxiv, MDPI all returned 403), so findings are
drawn from abstracts, indexed summaries and the authors' own stated
conclusions rather than from full-text reading. That is a real limit on
depth and is flagged rather than hidden: where a claim below rests on an
abstract alone, it says so.

## 2. First, the literature corroborates our own measurement

Our finding was that the bare 12-6 nonbonded ion fails to hold both the
ligand contact (0.0% occupancy) and the histidine triad (all three
coordinated in 11.9% / 5.0% / 61.4% of frames across three runs, His119
ranging 6.9–66.3%).

Melse et al. [1][2] benchmarked non-polarizable Zn²⁺ models specifically
in **ligand binding sites**, using **carbonic anhydrase II** as their
monometallic test system — the same protein as VAL-005, with a
sulfonamide inhibitor whose nitrogen coordinates the zinc. Their stated
conclusions:

> the nonbonded (12-6 LJ) models struggle most in the description of
> Zn²⁺-biomolecule interactions

> the strongest difference in performance of these Zn²⁺ models can be
> found in the description of interactions between Zn²⁺ and **non-charged
> ligating atoms, such as the imidazole nitrogen in histidine residues**

That is a precise, independent account of the histidine half of our
failure. Pang [4] reported the same class of result two decades earlier
in phosphotriesterase: under the nonbonded method the simulated active
site diverged strikingly from the X-ray structure and could not be fitted
into its electron density map, and the paper closes by advising "caution
[...] in the MD simulations using the nonbonded method."

**This matters for framing.** Our 0.0% result is not an anomaly of our
pipeline, our system, or our protocol. It is the documented behaviour of
this model class in exactly this kind of site, reported repeatedly since
2001. Dock2MD's defect was never that it chose a nonbonded ion; it was
that it could not tell the choice had failed.

## 3. Candidate 1 — Cationic dummy atom

**What it is.** The metal's positive charge is transferred onto dummy
particles bonded to the central ion in a predefined coordination
geometry, imposing an orientational requirement on the ligands while the
site itself stays formally nonbonded. Pang [3][4] first parameterized it
for tetrahedral Zn²⁺.

**Scientific validity for this class of site — strong, with a caveat that
must not be skipped.** Pang's parameterization targets exactly the
four-ligand tetrahedral zinc coordination VAL-005 has, and was
demonstrated on farnesyltransferase [3] and on the two bridged zincs of
phosphotriesterase [4], where the Zn–Zn distance reproduced X-ray to
0.08 Å. Most directly relevant: Oelschlaeger et al. [7] applied it to a
binuclear zinc β-lactamase **in complex with an inhibitor**, and report
that it "maintained the initial, experimentally determined geometry of
the metal-containing active site" with tetrahedral coordination stable
for free enzyme, inhibitor complex and substrate complex alike. An
inhibitor coordinating a zinc, geometry preserved, is the closest
published analogue to our case that this audit found.

**The caveat.** Melse et al. [2] conclude that "the octahedral dummy-atom
models result in highly stable simulations and correct Zn²⁺ coordination,
and are therefore highly suitable for binding sites containing an
**octahedral** coordinated Zn²⁺ ion." That recommendation is explicitly
scoped to octahedral sites, and Duarte et al.'s widely used refined
parameters [5] are likewise for **octahedrally** coordinated Zn²⁺. Our
site is tetrahedral. **Taking "dummy models perform best" from Melse and
applying Duarte's octahedral parameters to a tetrahedral site would be a
misreading of both papers.** The tetrahedral variant (Pang) and the
octahedral variant (Duarte, Åqvist/Warshel lineage) are different
parameter sets for different geometries, and only the former matches
VAL-005.

**Workflow compatibility — the best of the three.** Duarte et al. [5]
state their parameters are "easily transferable to any force field that
describes nonbonded interactions using Coulomb and Lennard-Jones
potentials", which is precisely what GROMACS provides. A dummy model is
expressible as an ordinary `moleculetype` — a central particle plus
bonded dummies — using only facilities GROMACS already has. No patched
binary, no tabulated potential, no engine feature request.

**Ligand exchange is retained.** The site stays nonbonded, so the model
does not forbid the coordination from changing. This matters for a
pipeline that may be asked whether a predicted pose *does* coordinate —
see §5.

**Implementation burden — moderate.** A new `moleculetype` with dummy
particles, correct mass and charge partitioning, and the constraints that
hold the dummies in tetrahedral arrangement. It changes topology
generation, which is where the freeze and the Lane 3 gate bite.

## 4. Candidate 2 — 12-6-4 Lennard-Jones

**What it is.** Adds a −C₄/r⁴ ion-induced-dipole term to the 12-6 form.
Li & Merz [8][9] developed and parameterized it; the 2013 paper [8] that
often gets cited in this context is in fact the **12-6** PME-compatible
parameter set, with the 12-6-4 model coming later [9] — worth stating,
because "Li & Merz 2013" and "the 12-6-4 model" are not the same thing.

**Scientific validity — genuinely improves one half of our problem.**
Melse et al. [2] found that "the inclusion of ion-induced dipole effects
strongly improves the description between Zn²⁺ and non-charged ligating
atoms" — i.e. exactly the histidine-imidazole interaction that is
failing in our runs. On that axis it is the targeted fix.

**But it fails our site's geometry.** Volkenandt et al. [6] report that
"the most flexible non-bonded 12-6-4 Lennard–Jones-type model shows a
preference for **six-fold** coordination of the Zn²⁺-ions in
contradiction to the crystal structure", where the cationic dummy model
"favours tetrahedral geometry". A model that prefers six-fold
coordination in a tetrahedral site would fail pre-registered criterion
**C3** (mean first-shell donors must not exceed 4.5) and likely **C5**
(tetrahedral angles).

> Worth recording as a pre-registration check that worked: C3's upper
> bound of 4.5 and C6's "no second ligand donor" rule were set from the
> crystal structures, in a commit that landed **before** this audit began
> and before [6] was read. They were not written to exclude this
> candidate. This is the difference the pre-registration was for.

**Workflow compatibility — this is the decisive finding, and it is
disqualifying for our stack.** GROMACS does **not** natively implement
the 12-6-4 potential. The r⁻⁴ term is an AMBER feature, enabled with
`lj1264=1`, and in AMBER it is **CPU-only** — sander and pmemd, not GPU.
Converting such parameters from an AMBER topology into GROMACS is an
open, known problem (a standing ParmEd issue, and repeated unresolved
GROMACS user-forum threads on exactly this). Using it here would mean
tabulated potentials or a patched engine.

That collides directly with two standing constraints: infrastructure is
frozen and requires validation evidence, and MD Protocol v1 is frozen.
"Adopt a model our simulation engine cannot express" is not a
capability decision, it is an engine port.

## 5. Candidate 3 — Bonded (MCPB.py / ZAFF / EZAFF)

**What it is.** Explicit bonds, angles and RESP charges for the metal
centre, derived from QM. MCPB.py [10] supports 80+ metal ions and several
AMBER force fields; ZAFF/EZAFF [11] covers four-, five- and
six-coordinate zinc; Lin & Wang [12] derived AMBER-compatible zinc
parameters validated on — notably — a **carbonic anhydrase II
protein–ligand complex**.

**Scientific validity — the strongest on geometry, by construction.**
Volkenandt et al. [6] find the bonded EZAFF model "by construction, best
preserves the initial geometry of a regular or slightly distorted
tetrahedron", and conclude it is "the best model for structural zinc ions
in a given geometry", while noting that "in more complicated cases [...]
more flexible models may be advantageous."

**Two problems, and the second is close to disqualifying for our use
case.**

*Automation.* Hu & Ryde [13] examined ways of obtaining MM parameters for
metal sites across the 12 most common Zn²⁺ sites and concluded that "the
parametrization of metal sites is **hard to treat with automatic
methods**", with the accurate route taking "several days and
requir[ing] significant human intervention". Dock2MD is an automated
pipeline. A model whose parameterization the literature describes as
resistant to automation is a poor fit for a package whose entire claim is
that it automates preparation — and shipping a half-automated version
would reproduce DD-201's defect in a new place: a system that looks
prepared and is not.

*The epistemic problem, which is specific to us.* A bonded model
**fixes the coordination topology in advance**: you must declare which
atoms are in the first shell before you simulate, and thereafter they
cannot leave and nothing can join. In a docking→MD pipeline the ligand
pose is *predicted*. Encoding "the ligand's N13 is bonded to the zinc"
into the topology and then reporting that the ligand stayed coordinated
would be assuming the conclusion. For a user who knows their site and
wants a stable simulation of it, that is fine and appropriate. For
Dock2MD's benchmark use — where the question is whether the modelled
coordination *is* the experimental one — it is close to circular.

This is not an argument that bonded models are bad. It is an argument
that the pipeline's purpose constrains which model is admissible, and
that the constraint runs opposite to the geometry-preservation ranking.

## 6. Summary against the four axes

| | Cationic dummy (tetrahedral, Pang) | 12-6-4 | Bonded (MCPB/EZAFF) |
|---|---|---|---|
| Scientific validity, this site | strong; tetrahedral by design; demonstrated with a coordinating inhibitor [7] | improves histidine interaction [2] but prefers six-fold coordination [6] | strongest geometry preservation [6] |
| GROMACS/ACPYPE compatibility | **native** — Coulomb + LJ only [5] | **not natively supported**; AMBER-only, CPU-only; conversion unsolved | AMBER-native; needs conversion, plus a QM step |
| Reproducibility | published parameters, deterministic | published parameters, but engine-dependent | QM-dependent; "significant human intervention" [13] |
| Implementation burden | moderate: one `moleculetype` | high: tabulated potentials or engine port | high: per-site QM, resists automation [13] |
| Allows ligand exchange | yes | yes | **no** — topology fixed in advance |

## 7. What goes forward, and what does not

**Recommended to enter the S1/S2 screens: the tetrahedral cationic dummy
model.** It is the only candidate that is simultaneously (a) parameterized
for the geometry this site actually has, (b) expressible in GROMACS
without an engine change, and (c) compatible with the pipeline's need not
to presuppose the coordination it reports.

**Recommended to be excluded before screening: 12-6-4**, on compatibility
rather than on science. It is not expressible in our engine, and adopting
it would be an infrastructure port under a standing freeze. Its
scientific weakness for tetrahedral sites [6] is a second, independent
reason, but the engine finding alone settles it.

**Recommended to be deferred, not rejected: bonded.** It is the
scientifically strongest option for geometry preservation and it is what
a user with a known, non-exchanging site should eventually be offered. It
is a poor first choice for an automated pipeline [13] and a poor choice
for the benchmark specifically (§5). If the dummy model fails the
pre-registered criteria, bonded is the next candidate to consider — as a
user-declared, opt-in path, not an automatic default.

**This is a screening recommendation, not a selection.** The dummy model
has not been tested here. It may fail S1, S2, or any of C1–C6. Per
DD-201 §9 and §6 of the criteria, if it fails, that is a reportable
finding about metal-site MD in automated pipelines — not grounds to
adjust a threshold, to fall back to whichever candidate scored least
badly, or to proceed to a long run.

## 8. Open questions this audit could not close

- **Full text was unavailable** for [1], [2], [6] and [5] (publisher 403s).
  The conclusions quoted are the authors' own, from abstracts and indexed
  summaries, but the per-model numbers behind them were not read. Before
  any parameter set is adopted, its source paper should be read in full.
- **Which tetrahedral Zn²⁺ dummy parameter set** — Pang's original, or a
  later refinement — has not been settled, and the octahedral/tetrahedral
  distinction in §3 makes that choice load-bearing rather than cosmetic.
- **Whether the dummy model's charge partitioning is compatible with
  ACPYPE's ligand topology** at the merge step is unknown and is a real
  integration risk, separate from the science.
- **Ligand protonation is held fixed** throughout, per §7 of the criteria.
  The interaction between metal model and the anionic sulfonamidate is
  not assessed here and must not be varied in the same experiment.

## References

[1] Melse O, et al. *Benchmarking biomolecular force field-based Zn²⁺ for
mono- and bimetallic ligand binding sites.* J Comput Chem 2022/2023.
<https://onlinelibrary.wiley.com/doi/full/10.1002/jcc.27052>

[2] Melse O, et al. *Assessment of Molecular Mechanics-based Zn²⁺ Models
in Mono- and Bimetallic Ligand Binding Sites.* bioRxiv 2021.
<https://www.biorxiv.org/content/10.1101/2021.06.28.450184v1.full>

[3] Pang YP, et al. *Successful molecular dynamics simulation of the
zinc-bound farnesyltransferase using the cationic dummy atom approach.*
Protein Sci 2000;9:1857–1865.

[4] Pang YP. *Successful molecular dynamics simulation of two zinc
complexes bridged by a hydroxide in phosphotriesterase using the cationic
dummy atom method.* Proteins 2001;45:183–189.
<https://onlinelibrary.wiley.com/doi/abs/10.1002/prot.1138>

[5] Duarte F, Bauer P, Barrozo A, Amrein B, Purg M, Åqvist J, Kamerlin SCL.
*Force field independent metal parameters using a nonbonded dummy model.*
J Phys Chem B 2014;118:4351–4362. <https://pubs.acs.org/doi/10.1021/jp501737x>

[6] Volkenandt S, et al. *Comparison of Empirical Zn²⁺ Models in
Protein–DNA Complexes.* Biophysica 2023;3:14.
<https://dx.doi.org/10.3390/biophysica3010014>

[7] Oelschlaeger P, et al. *Insight into the mechanism of the IMP-1
metallo-β-lactamase by molecular dynamics simulations.* Protein Eng
2003;16:341–350.

[8] Li P, Roberts BP, Chakravorty DK, Merz KM. *Rational design of
particle mesh Ewald compatible Lennard-Jones parameters for +2 metal
cations in explicit solvent.* J Chem Theory Comput 2013;9:2733–2748.
<https://pubs.acs.org/doi/10.1021/ct400146w>

[9] Li P, Merz KM. *Parameterization of highly charged metal ions using
the 12-6-4 LJ-type nonbonded model in explicit water.* J Phys Chem B
2015;119:883–895. <https://pubs.acs.org/doi/10.1021/jp505875v>

[10] Li P, Merz KM. *MCPB.py: A Python based metal center parameter
builder.* J Chem Inf Model 2016;56:599–604.
<https://pubs.acs.org/doi/10.1021/acs.jcim.5b00674>

[11] Yu Z, et al. *Extended Zinc AMBER Force Field (EZAFF).* J Chem Theory
Comput 2018;14:242–254.

[12] Lin F, Wang R. *Systematic derivation of AMBER force field parameters
applicable to zinc-containing systems.* J Chem Theory Comput
2010;6:1852–1870.

[13] Hu L, Ryde U. *Comparison of methods to obtain force-field parameters
for metal sites.* J Chem Theory Comput 2011;7:2452–2463.

[14] Liao Q, Kamerlin SCL, et al. *Extending the nonbonded cationic dummy
model to account for ion-induced dipole interactions.* J Phys Chem Lett
2017;8:5408–5414. <https://pubs.acs.org/doi/10.1021/acs.jpclett.7b02358>
